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
enum class Frame { Original, Translated, Rotated };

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
    Frame CoordinateFrame, std::size_t FirstId)
{
    Face::PointsArrayType nodes;
    for (std::size_t i = 0; i < N; ++i) {
        const auto index = (i + Shift) % N;
        const auto& point = rPolygon[index];
        const auto x = Transform(point[0], point[1], Z, CoordinateFrame, true);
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

template<std::size_t N, bool TBelong>
bool Measure(std::ostream& rOut, std::string_view Fixture, double Target,
    const Face& rSlave, const Vec& rSlaveNormal, const Face& rMaster, const Vec& rMasterNormal,
    std::size_t SlaveShift, std::size_t MasterShift, bool Exchange, Frame CoordinateFrame,
    double Separation, std::size_t Order)
{
    using Utility = ExactMortarIntegrationUtility<3, N, TBelong>;
    Utility utility(Order, 1e24); // Same distance threshold as C01a, default triangulation.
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
    rOut << ',' << (passed ? "PASS" : "FAIL") << '\n';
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
}

int main(int argc, char** argv)
{
    if (argc != 2) {
        std::cerr << "Usage: mortar_segmentation <raw.csv>\n";
        return 2;
    }
    std::ofstream out(argv[1]);
    out << std::setprecision(17);
    out << "fixture,t_belong,slave_shift,master_shift,exchange,frame,separation_mm,order,analytical_mm2,"
           "slave_xyz,master_xyz,slave_normal,master_normal,cell_intersects,quadrature_intersects,"
           "cell_count,cells,cell_area_mm2,point_count,quadrature,weight_sum_mm2,status\n";
    std::size_t failures = Sweep<3>(out, "G01", 14.0625,
        {{{12.5, 0}, {2.5, 10}, {12.5, 10}}}, {{{0, 0}, {10, 0}, {10, 10}}});
    failures += Sweep<3>(out, "G02", 6.25,
        {{{15, 0}, {5, 10}, {15, 10}}}, {{{0, 0}, {10, 10}, {0, 10}}});
    failures += Sweep<4>(out, "G03", 98.5,
        {{{0.15, 0}, {0.15, 10}, {10.15, 10}, {10.15, 0}}}, {{{0, 0}, {10, 0}, {10, 10}, {0, 10}}});
    out.close();
    if (!out) {
        std::cerr << "Could not write " << argv[1] << '\n';
        return 2;
    }
    std::cout << failures << " rows failed the analytical area tolerance of 1e-8 mm^2\n";
    return failures == 0 ? 0 : 1;
}
