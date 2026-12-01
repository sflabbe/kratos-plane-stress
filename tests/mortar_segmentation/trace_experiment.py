"""Generate trace-only and single-change experiments from the pinned Core source."""
from pathlib import Path
import sys

source, target, diagnostic = map(Path, sys.argv[1:4])
mode = sys.argv[4]
if mode not in ("stock", "duplicates", "parallel", "duplicates_parallel", "jacobian"):
    raise ValueError(f"Unknown experiment {mode}")
target.mkdir(parents=True, exist_ok=True)
(target / "utilities").mkdir(exist_ok=True)
stem = "exact_mortar_segmentation_utility"
h = (source / "kratos/utilities" / (stem + ".h")).read_text()
c = (source / "kratos/utilities" / (stem + ".cpp")).read_text()

h = h.replace("#pragma once", "#pragma once\n#include <iostream>")
h = h.replace("if (std::abs(denom) < tolerance) // NOTE: Collinear",
              'std::clog << "  denominator " << denom << "\\n";\n        if (std::abs(denom) < tolerance) // NOTE: Collinear')
h = h.replace("if (s >= -tolerance", 'std::clog << "  parameters " << s << " " << t << "\\n";\n        if (s >= -tolerance')
h = h.replace("return rPointDest.Distance(rPointOrig) < tolerance;",
              'const double distance = rPointDest.Distance(rPointOrig);\n'
              '        std::clog << "  duplicate " << rPointOrig.Coordinates() << " vs " << rPointDest.Coordinates()\n'
              '                  << ": " << distance << " < " << tolerance << " -> " << (distance < tolerance) << "\\n";\n'
              '        return distance < tolerance;')
h = h.replace("rAllInside[i_node] = rGeometry1.IsInside( rGeometry2[i_node].Coordinates( ), projected_gp_local, Tolerance) ;",
              """rAllInside[i_node] = rGeometry1.IsInside( rGeometry2[i_node].Coordinates( ), projected_gp_local, Tolerance) ;
            std::clog << "  inside node " << i_node << " " << rGeometry2[i_node].Coordinates()
                      << " -> " << rAllInside[i_node] << " local " << projected_gp_local << '\\n';""")
h = h.replace("rPointList.push_back(rThisGeometry[i_node]);", """{
                    rPointList.push_back(rThisGeometry[i_node]);
                    std::clog << "  accepted interior " << rThisGeometry[i_node].Coordinates() << '\\n';
                }""")
h = h.replace("rPointList.push_back(PointBelong<TNumNodes, TNumNodesMaster>(rThisGeometry[i_node].Coordinates(), static_cast<BelongType>(initial_index + i_node)));",
              """rPointList.push_back(PointBelong<TNumNodes, TNumNodesMaster>(rThisGeometry[i_node].Coordinates(), static_cast<BelongType>(initial_index + i_node)));
                    std::clog << "  accepted interior " << rThisGeometry[i_node].Coordinates()
                              << " code " << initial_index + i_node << '\\n';""")
if mode in ("duplicates", "duplicates_parallel"):
    h = h.replace("const double tolerance = 1.0e-15;\n        const double distance",
                  "const double tolerance = 1.0e-14;\n        const double distance")
if mode in ("parallel", "duplicates_parallel"):
    h = h.replace("if (std::abs(denom) < tolerance) // NOTE: Collinear",
                  """if (std::abs(denom) <= 8.0 * std::numeric_limits<double>::epsilon()
            * std::hypot(s_orig1_orig2_x, s_orig1_orig2_y)
            * std::hypot(s_dest1_dest2_x, s_dest1_dest2_y)) // Experimental parallel guard""")
c = "#include <iostream>\n" + c
c = c.replace("v /= norm_2(v);", 'std::clog << "  angular axis " << v << " norm " << norm_2(v) << "\\n";\n    v /= norm_2(v);')
c = c.replace("return MortarUtilities::SortIndexes<double>(angles);", """auto indexes = MortarUtilities::SortIndexes<double>(angles);
    for (const auto i : indexes) std::clog << "  angular index " << i + 1 << " angle " << angles[i] << '\\n';
    return indexes;""")
c = c.replace("Point intersected_point;\n            const bool intersected", """std::clog << "  edge pair " << i_edge << "-" << ip_edge << " / " << j_edge << "-" << jp_edge << '\\n';
            Point intersected_point;
            const bool intersected""")
c = c.replace("intersected_point.Coordinates()[2] = z_ref;", """intersected_point.Coordinates()[2] = z_ref;
                std::clog << "  edge candidate " << intersected_point.Coordinates() << '\\n';""")
c = c.replace("// We do the clipping\n", """std::clog << "  projected slave";
    for (const auto& r_p : rSlaveGeometry) std::clog << " " << r_p.Coordinates();
    std::clog << "\\n  projected master";
    for (const auto& r_p : rMasterGeometry) std::clog << " " << r_p.Coordinates();
    std::clog << '\\n';
    // We do the clipping
""")
c = c.replace("// We compose the triangles\n", """// We compose the triangles
    for (const auto& r_p : rPointList) {
        std::clog << "  polygon vertex " << r_p.Coordinates();
        if constexpr (TBelong) std::clog << " code " << static_cast<int>(r_p.GetBelong());
        std::clog << '\\n';
    }
""")
c = c.replace("if (!center_is_inside) {", """std::clog << "  cell " << points_locals_slave[0].Coordinates() << ' '
                          << points_locals_slave[1].Coordinates() << ' ' << points_locals_slave[2].Coordinates()
                          << " centers " << auxiliar_slave_center_local_coords << " "
                          << auxiliar_master_center_local_coords << " accepted " << center_is_inside << '\\n';
                if (!center_is_inside) {""")
c = c.replace("const array_1d<double, 3>& coordinates = local_point_parent.Coordinates();",
              """const array_1d<double, 3>& coordinates = local_point_parent.Coordinates();
            if constexpr (TDim == 3) {
                array_1d<double, 3> cross;
                MathUtils<double>::CrossProduct(cross, *points_array(1) - *points_array(0), *points_array(2) - *points_array(0));
                std::clog << "  quadrature cell " << i_geom << " direct area " << 0.5 * norm_2(cross)
                          << " detJ " << det_J << " point " << coordinates << " weight " << weight * det_J << '\\n';
            }""")
if mode == "jacobian":
    c = c.replace(
        "const double det_J = decomp_geom.DeterminantOfJacobian( local_point_decomp ) * (TDim == 2 ? 2.0 : 1.0);",
        """double det_J;
            if constexpr (TDim == 3) {
                array_1d<double, 3> cross;
                MathUtils<double>::CrossProduct(cross, *points_array(1) - *points_array(0), *points_array(2) - *points_array(0));
                det_J = norm_2(cross);
            } else {
                det_J = 2.0 * decomp_geom.DeterminantOfJacobian(local_point_decomp);
            }""")
(target / "utilities" / (stem + ".h")).write_text(h)
(target / (stem + ".cpp")).write_text(c)

d = diagnostic.read_text()
d = d.replace("    using Utility = ExactMortarIntegrationUtility<3, N, TBelong, M>;", """    if (Order != 2 || CoordinateFrame != Frame::Original || Separation != 0.0 || Exchange ||
        !((SlaveShift == 0 && MasterShift == 0) || (Fixture == "G03" && SlaveShift == 1 && MasterShift == 2))) return true;
    std::clog << std::setprecision(17) << "\\n" << Fixture << " belong=" << TBelong
              << " shifts=" << SlaveShift << "," << MasterShift << "\\n";
    using Utility = ExactMortarIntegrationUtility<3, N, TBelong, M>;""")
(target / "trace.cpp").write_text(d)
