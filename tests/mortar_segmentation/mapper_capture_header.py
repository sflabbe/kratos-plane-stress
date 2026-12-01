"""Prepare a diagnostic-only mapper header that records node 744 contributions."""
from pathlib import Path
import sys

source, target = map(Path, sys.argv[1:])
text = source.read_text()
marker = "                /* We compute the residual */"
assert text.count(marker) == 1
capture = """                if (Iteration == 0 && MortarUtilities::SizeToCompute<TDim, TVarType>() == 3 &&
                    TDim == 3 && TNumNodes == 4 && TNumNodesMaster == 3 &&
                    std::any_of(r_slave_geometry.begin(), r_slave_geometry.end(),
                        [](const auto& rNode) { return rNode.Id() == 744; })) {
                    std::cout << std::setprecision(17) << "MORTAR_PAIR " << rGeometricalObject.Id() << ' ' << master_id;
                    for (const auto* p_geometry : std::array<const GeometryType*, 2>{&r_slave_geometry, &r_master_geometry}) {
                        for (const auto& r_node : *p_geometry) {
                            std::cout << ' ' << r_node.Id();
                            for (double value : r_node.Coordinates()) std::cout << ' ' << value;
                        }
                    }
                    for (const auto& r_node : r_slave_geometry) {
                        for (double value : r_node.FastGetSolutionStepValue(NORMAL)) std::cout << ' ' << value;
                    }
                    for (double value : slave_normal) std::cout << ' ' << value;
                    for (double value : master_normal) std::cout << ' ' << value;
                    std::cout << ' ' << geometrical_objects_points_slave.size();
                    for (const auto& r_cell : geometrical_objects_points_slave) {
                        for (const auto& r_point : r_cell) std::cout << ' ' << r_point.X() << ' ' << r_point.Y();
                    }
                    for (IndexType i = 0; i < TNumNodes; ++i) {
                        for (IndexType j = 0; j < TNumNodes; ++j) std::cout << ' ' << rThisMortarOperators.DOperator(i,j);
                        for (IndexType j = 0; j < TNumNodesMaster; ++j) std::cout << ' ' << rThisMortarOperators.MOperator(i,j);
                        for (IndexType j = 0; j < TNumNodes; ++j) std::cout << ' ' << Ae(i,j);
                    }
                    std::cout << std::endl;
                }

"""
target.parent.mkdir(parents=True, exist_ok=True)
target.write_text("#include <iomanip>\n#include <iostream>\n" + text.replace(marker, capture + marker))
