// Task 03a: call the pinned KratosCore implementation without contact conditions.
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string_view>

#include "geometries/quadrilateral_3d_4.h"
#include "geometries/triangle_3d_3.h"
#include "utilities/exact_mortar_segmentation_utility.h"
#include "utilities/math_utils.h"

namespace
{
using namespace Kratos;
using Vec = array_1d<double, 3>;
using Face = Geometry<Node>;
using XY = std::array<double, 2>;
enum class Frame { Original, Translated, Rotated, X, Y, Z, XYZ };

struct CaseOptions {
    double Scale = 1.0;
    double Offset = 0.0;
    double ZeroFactor = 1.0;
    bool Extended = false;
};

Vec Transform(double X, double Y, double Z, Frame CoordinateFrame, bool IsPoint)
{
    if (CoordinateFrame == Frame::Rotated) {
        return Vec{0.6*X - 0.48*Y + 0.64*Z, 0.8*X + 0.36*Y - 0.48*Z, 0.8*Y + 0.6*Z};
    }
    if (CoordinateFrame == Frame::Translated && IsPoint) {
        return Vec{X+3.0, Y-7.0, Z+11.0};
    }
    return Vec{X, Y, Z};
}

template<std::size_t N>
Face::Pointer MakeFace(const std::array<XY, N>& rPolygon, std::size_t Shift, double Z,
    Frame CoordinateFrame, std::size_t FirstId, const CaseOptions& rOptions = {})
{
    Face::PointsArrayType nodes;
    for (std::size_t i = 0; i < N; ++i) {
        const auto index = (i + Shift) % N;
        const auto& point = rPolygon[index];
        auto x = Transform(rOptions.Scale*point[0], rOptions.Scale*point[1], Z, CoordinateFrame, true);
        if (CoordinateFrame == Frame::X || CoordinateFrame == Frame::XYZ) x[0] += rOptions.Offset;
        if (CoordinateFrame == Frame::Y || CoordinateFrame == Frame::XYZ) x[1] += rOptions.Offset;
        if (CoordinateFrame == Frame::Z || CoordinateFrame == Frame::XYZ) x[2] += rOptions.Offset;
        if (CoordinateFrame == Frame::Rotated && rOptions.Offset != 0.0) {
            const double component = rOptions.Offset / std::sqrt(3.0);
            for (auto& coordinate : x) coordinate += component;
        }
        nodes.push_back(Kratos::make_intrusive<Node>(FirstId + index, x[0], x[1], x[2]));
    }
    if constexpr (N == 3) {
        return Kratos::make_shared<Triangle3D3<Node>>(nodes);
    } else {
        return Kratos::make_shared<Quadrilateral3D4<Node>>(nodes);
    }
}

void WriteNumber(std::ostream& rOut, double Value, bool IsJson = false)
{
    if (std::isfinite(Value)) {
        rOut << Value;
    } else {
        if (IsJson) rOut << "\"\""; // Escape quotes inside the surrounding CSV field.
        rOut << (std::isnan(Value) ? "nan" : (Value < 0 ? "-inf" : "inf"));
        if (IsJson) rOut << "\"\"";
    }
}

void WriteVector(std::ostream& rOut, const Vec& rVector)
{
    rOut << '[';
    for (std::size_t i = 0; i < rVector.size(); ++i) {
        if (i) rOut << ',';
        WriteNumber(rOut, rVector[i], true);
    }
    rOut << ']';
}

void WriteFace(std::ostream& rOut, const Face& rFace)
{
    rOut << "\"[";
    for (std::size_t i = 0; i < rFace.PointsNumber(); ++i) {
        if (i) rOut << ',';
        WriteVector(rOut, rFace[i].Coordinates());
    }
    rOut << "]\",";
}

template<std::size_t N, bool TBelong, std::size_t M = N>
bool Measure(std::ostream& rOut, std::string_view Fixture, double Target,
    const Face& rSlave, const Vec& rSlaveNormal, const Face& rMaster, const Vec& rMasterNormal,
    std::size_t SlaveShift, std::size_t MasterShift, bool Exchange, Frame CoordinateFrame,
    double Separation, std::size_t Order, const CaseOptions& rOptions = {})
{
    using Utility = ExactMortarIntegrationUtility<3, N, TBelong, M>;
    Utility utility(Order, 1e24, 0, rOptions.ZeroFactor); // Same distance threshold as C01a, default triangulation.
    typename Utility::ConditionArrayListType cells;
    typename Utility::IntegrationPointsType quadrature;
    const bool intersects = utility.GetExactIntegration(rSlave, rSlaveNormal, rMaster, rMasterNormal, cells);
    const bool quadrature_intersects =
        utility.GetExactIntegration(rSlave, rSlaveNormal, rMaster, rMasterNormal, quadrature);

    rOut << Fixture << ',' << TBelong << ',' << SlaveShift << ',' << MasterShift << ',' << Exchange
         << ',' << static_cast<int>(CoordinateFrame) << ',' << Separation << ',' << Order << ',' << Target << ',';
    WriteFace(rOut, rSlave);
    WriteFace(rOut, rMaster);
    rOut << '"';
    WriteVector(rOut, rSlaveNormal);
    rOut << "\",\"";
    WriteVector(rOut, rMasterNormal);
    rOut << "\"," << intersects << ',' << quadrature_intersects << ',' << cells.size() << ",\"[";

    double area_sum = 0.0;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        if (i) rOut << ',';
        rOut << "[[";
        std::array<Vec, 3> global;
        const auto& cell = cells[i];
        for (std::size_t j = 0; j < cell.size(); ++j) {
            if (j) rOut << ',';
            rSlave.GlobalCoordinates(global[j], cell[j]);
            rOut << '[';
            WriteVector(rOut, cell[j]);
            rOut << ',';
            WriteVector(rOut, global[j]);
            if constexpr (TBelong) {
                rOut << ',' << static_cast<int>(cell[j].GetBelong());
            }
            rOut << ']';
        }
        Vec cross;
        MathUtils<double>::CrossProduct(cross, global[1]-global[0], global[2]-global[0]);
        const double area = 0.5*norm_2(cross);
        rOut << "],";
        WriteNumber(rOut, area, true);
        rOut << ']';
        area_sum += area;
    }
    rOut << "]\",";
    WriteNumber(rOut, area_sum);
    rOut << ',' << quadrature.size() << ",\"[";
    double weight_sum = 0.0;
    for (std::size_t i = 0; i < quadrature.size(); ++i) {
        if (i) rOut << ',';
        const auto& point = quadrature[i];
        Vec global;
        rSlave.GlobalCoordinates(global, point.Coordinates());
        rOut << '[';
        WriteVector(rOut, point.Coordinates());
        rOut << ',';
        WriteVector(rOut, global);
        rOut << ',';
        WriteNumber(rOut, point.Weight(), true);
        rOut << ']';
        weight_sum += point.Weight();
    }
    const bool passed = intersects && quadrature_intersects
        && std::abs(area_sum-Target) <= 1e-8 && std::abs(weight_sum-Target) <= 1e-8;
    rOut << "]\",";
    WriteNumber(rOut, weight_sum);
    rOut << ',' << (passed ? "PASS" : "FAIL");
    if (rOptions.Extended) {
        rOut << ',' << rOptions.Scale << ',' << rOptions.Offset << ',' << rOptions.ZeroFactor;
    }
    rOut << '\n';
    return passed;
}

template<std::size_t N>
std::size_t Sweep(std::ostream& rOut, std::string_view Fixture, double Target,
    const std::array<XY, N>& rSlave, const std::array<XY, N>& rMaster)
{
    std::size_t failures = 0;
    for (const auto frame : {Frame::Original, Frame::Translated, Frame::Rotated}) {
        const auto slave_normal = Transform(0, 0, -1, frame, false);
        const auto master_normal = Transform(0, 0, 1, frame, false);
        for (const double gap : {0.0, 0.05}) {
            for (std::size_t s = 0; s < N; ++s) {
                for (std::size_t m = 0; m < N; ++m) {
                    const auto slave = MakeFace(rSlave, s, -gap, frame, 1);
                    const auto master = MakeFace(rMaster, m, 0, frame, N+1);
                    for (const bool exchange : {false, true}) {
                        const auto& a = exchange ? *master : *slave;
                        const auto& b = exchange ? *slave : *master;
                        const auto& na = exchange ? master_normal : slave_normal;
                        const auto& nb = exchange ? slave_normal : master_normal;
                        for (const std::size_t order : {1, 2, 4}) {
                            failures += !Measure<N, false>(
                                rOut, Fixture, Target, a, na, b, nb, s, m, exchange, frame, gap, order);
                            failures += !Measure<N, true>(
                                rOut, Fixture, Target, a, na, b, nb, s, m, exchange, frame, gap, order);
                        }
                    }
                }
            }
        }
    }
    return failures;
}

template<std::size_t N, std::size_t M>
void MeasureExtended(std::ostream& rOut, std::string_view Fixture, double Target,
    const std::array<XY, N>& rSlave, const std::array<XY, M>& rMaster,
    std::size_t SlaveShift, std::size_t MasterShift, Frame CoordinateFrame, CaseOptions Options)
{
    Options.Extended = true;
    const auto slave = MakeFace(rSlave, SlaveShift, 0, CoordinateFrame, 1, Options);
    const auto master = MakeFace(rMaster, MasterShift, 0, CoordinateFrame, N+1, Options);
    const auto area = Target * Options.Scale * Options.Scale;
    const auto slave_normal = Transform(0, 0, -1, CoordinateFrame, false);
    const auto master_normal = Transform(0, 0, 1, CoordinateFrame, false);
    for (const std::size_t order : {1, 2, 4}) {
        Measure<N, false, M>(rOut, Fixture, area, *slave, slave_normal, *master, master_normal,
            SlaveShift, MasterShift, false, CoordinateFrame, 0, order, Options);
        Measure<N, true, M>(rOut, Fixture, area, *slave, slave_normal, *master, master_normal,
            SlaveShift, MasterShift, false, CoordinateFrame, 0, order, Options);
    }
}

template<std::size_t N>
void SweepTranslations(std::ostream& rOut, std::string_view Fixture, double Target,
    const std::array<XY, N>& rSlave, const std::array<XY, N>& rMaster)
{
    for (const double offset : {0.0, 1e2, 1e3, 1e4, 1e5, 1e6}) {
        for (const auto frame : {Frame::Original, Frame::X, Frame::Y, Frame::Z, Frame::XYZ}) {
            if ((offset == 0.0) != (frame == Frame::Original)) continue;
            for (std::size_t s = 0; s < N; ++s) {
                for (std::size_t m = 0; m < N; ++m) {
                    MeasureExtended(rOut, Fixture, Target, rSlave, rMaster, s, m, frame, {1, offset});
                }
            }
        }
    }
}

template<std::size_t N>
void SweepRotatedTranslations(std::ostream& rOut, std::string_view Fixture, double Target,
    const std::array<XY, N>& rSlave, const std::array<XY, N>& rMaster)
{
    for (double offset : {0.0, 1e4, 1e6}) {
        for (std::size_t s = 0; s < N; ++s) {
            for (std::size_t m = 0; m < N; ++m) {
                MeasureExtended(rOut, Fixture, Target, rSlave, rMaster, s, m, Frame::Rotated, {1, offset});
            }
        }
    }
}

void SweepControls(std::ostream& rOut)
{
    const std::array<XY, 4> slave{{{0, 0}, {0, 1}, {1, 1}, {1, 0}}};
    const std::array<XY, 4> disjoint{{{2, 0}, {3, 0}, {3, 1}, {2, 1}}};
    const std::array<XY, 4> edge{{{1, 0}, {2, 0}, {2, 1}, {1, 1}}};
    const std::array<XY, 4> point{{{1, 1}, {2, 1}, {2, 2}, {1, 2}}};
    const std::array<XY, 4> strip_slave{{{0, 0}, {0, 0.01}, {1, 0.01}, {1, 0}}};
    const std::array<XY, 4> strip{{{1-1e-6, 0}, {2, 0}, {2, 0.01}, {1-1e-6, 0.01}}};
    constexpr double slope = 0x1p-31;
    const std::array<XY, 4> nearly_parallel{{{0, 0.25}, {1.5, 0.25}, {1.5, 1+slope}, {0, 1-slope/2}}};
    const std::array<XY, 3> clockwise_triangle{{{0.25, 0}, {0.25, 1}, {1.25, 0}}};
    const std::array<XY, 3> triangle{{{0.25, 0}, {1.25, 0}, {0.25, 1}}};
    const std::array<XY, 4> master{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
    for (const double factor : {1.0, 4.0}) {
        const CaseOptions options{1, 0, factor};
        const auto original = Frame::Original;
        MeasureExtended(rOut, "disjoint", 0, slave, disjoint, 0, 0, original, options);
        MeasureExtended(rOut, "edge-only", 0, slave, edge, 0, 0, original, options);
        MeasureExtended(rOut, "point-only", 0, slave, point, 0, 0, original, options);
        MeasureExtended(rOut, "thin", 1e-8, strip_slave, strip, 0, 0, original, options);
        MeasureExtended(rOut, "thin-shifted", 1e-8, strip_slave, strip, 0, 0, Frame::XYZ, {1, 1e4, factor});
        for (const double scale : {1e-3, 1.0, 1e3}) {
            MeasureExtended(rOut, "near-parallel", 0.75-slope/8, slave, nearly_parallel, 0, 0,
                original, {scale, 0, factor});
            MeasureExtended(rOut, "TRI3-QUAD4", 0.46875, clockwise_triangle, master, 0, 0,
                original, {scale, 0, factor});
            MeasureExtended(rOut, "QUAD4-TRI3", 0.46875, slave, triangle, 0, 0,
                original, {scale, 0, factor});
        }
    }
}

}

int main(int argc, char** argv)
{
    const std::string_view mode = argc == 3 ? argv[2] : "";
    if (argc != 2 && !(argc == 3 && (mode == "--extended" || mode == "--rotated-translated"))) {
        std::cerr << "Usage: mortar_segmentation <raw.csv> [--extended|--rotated-translated]\n";
        return 2;
    }
    std::ofstream out(argv[1]);
    out << std::setprecision(17);
    const std::array<XY, 3> g01_slave{{{12.5, 0}, {2.5, 10}, {12.5, 10}}};
    const std::array<XY, 3> g01_master{{{0, 0}, {10, 0}, {10, 10}}};
    const std::array<XY, 3> g02_slave{{{15, 0}, {5, 10}, {15, 10}}};
    const std::array<XY, 3> g02_master{{{0, 0}, {10, 10}, {0, 10}}};
    const std::array<XY, 4> g03_slave{{{0.15, 0}, {0.15, 10}, {10.15, 10}, {10.15, 0}}};
    const std::array<XY, 4> g03_master{{{0, 0}, {10, 0}, {10, 10}, {0, 10}}};
    out << "fixture,t_belong,slave_shift,master_shift,exchange,frame,separation_mm,order,analytical_mm2,"
           "slave_xyz,master_xyz,slave_normal,master_normal,cell_intersects,quadrature_intersects,"
           "cell_count,cells,cell_area_mm2,point_count,quadrature,weight_sum_mm2,status";
    const bool extended = argc == 3;
    std::size_t failures = 0;
    if (mode == "--rotated-translated") {
        out << ",scale,offset,zero_factor\n";
        SweepRotatedTranslations(out, "G01", 14.0625, g01_slave, g01_master);
        SweepRotatedTranslations(out, "G02", 6.25, g02_slave, g02_master);
        SweepRotatedTranslations(out, "G03", 98.5, g03_slave, g03_master);
    } else if (extended) {
        out << ",scale,offset,zero_factor\n";
        SweepTranslations(out, "G01", 14.0625, g01_slave, g01_master);
        SweepTranslations(out, "G02", 6.25, g02_slave, g02_master);
        SweepTranslations(out, "G03", 98.5, g03_slave, g03_master);
        for (const double scale : {1e-3, 1.0, 1e3}) {
            for (const double offset : {0.0, 1e4}) {
                MeasureExtended(out, "G03-scaled", 98.5, g03_slave, g03_master, 0, 0,
                    offset == 0.0 ? Frame::Original : Frame::XYZ, {scale, offset});
            }
        }
        SweepControls(out);
    } else {
        out << '\n';
        failures += Sweep(out, "G01", 14.0625, g01_slave, g01_master);
        failures += Sweep(out, "G02", 6.25, g02_slave, g02_master);
        failures += Sweep(out, "G03", 98.5, g03_slave, g03_master);
    }
    out.close();
    if (!out) {
        std::cerr << "Could not write " << argv[1] << '\n';
        return 2;
    }
    if (extended) return 0;
    std::cout << failures << " rows failed the analytical area tolerance of 1e-8 mm^2\n";
    return failures == 0 ? 0 : 1;
}
