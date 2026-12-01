// Focused checks and uninstrumented microbenchmarks of the production membership path.
#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <string_view>

#include "projected_quad_fixture.h"
#include "utilities/exact_mortar_segmentation_utility.h"

namespace
{
using namespace MortarMembershipProbe;
using Utility = ExactMortarIntegrationUtility<3, 4, false>;
using Face = Geometry<Node>;

class Membership : public Utility
{
public:
    explicit Membership(double Factor) : Utility(2, 1e24, 0, Factor) {}

    [[gnu::noinline]] unsigned Classify(Geometry<Point>& rFace, Geometry<Point>& rQuery)
    {
        array_1d<bool, 4> result;
        CheckInside(result, rFace, rQuery, GetZeroToleranceFactor() * ZeroTolerance);
        unsigned mask = 0;
        for (unsigned i = 0; i < 4; ++i) {
            mask |= static_cast<unsigned>(result[i]) << i;
        }
        return mask;
    }
};

class CountingQuad : public Quad
{
public:
    using Quad::Quad;
    mutable unsigned Calls = 0;

    bool IsInside(const Vec& rPoint, Vec& rLocal, const double Tolerance) const override
    {
        ++Calls;
        return Quad::IsInside(rPoint, rLocal, Tolerance);
    }
};

Quad Queries(const Vec& rPoint)
{
    return Quad(Points({rPoint, rPoint, rPoint, rPoint}));
}

bool Check(std::string_view Name, const std::array<Vec, 4>& rPolygon,
    const Vec& rPoint, bool Expected, double Factor = 1.0)
{
    Membership utility(Factor);
    auto query = Queries(rPoint);
    bool passed = true;
    for (unsigned reverse = 0; reverse < 2; ++reverse) {
        for (unsigned shift = 0; shift < 4; ++shift) {
            std::array<Vec, 4> vertices;
            for (unsigned i = 0; i < 4; ++i) {
                vertices[i] = rPolygon[(shift + (reverse ? 4-i : i)) % 4];
            }
            CountingQuad polygon(Points(vertices));
            unsigned mask = 0;
            bool threw = false;
            try {
                mask = utility.Classify(polygon, query);
            } catch (const std::exception&) {
                threw = true;
            }
            std::cout << Name << ',' << reverse << ',' << shift << ',' << Factor << ','
                      << Expected << ',' << (threw ? "exception" : std::to_string(mask))
                      << ',' << polygon.Calls << '\n';
            passed &= !threw && mask == (Expected ? 15u : 0u) && polygon.Calls == 0;
        }
    }
    return passed;
}

Face::Pointer MakeFace(const std::array<Vec, 4>& rCoordinates)
{
    Face::PointsArrayType nodes;
    for (unsigned i = 0; i < rCoordinates.size(); ++i) {
        const auto& r_p = rCoordinates[i];
        nodes.push_back(Kratos::make_intrusive<Node>(i + 1, r_p[0], r_p[1], r_p[2]));
    }
    return Kratos::make_shared<Quadrilateral3D4<Node>>(nodes);
}

template<bool TBelong>
bool ObserveSegmentation(std::string_view Name, const std::array<Vec, 4>& rPolygon,
    const std::array<Vec, 4>& rOther, bool Invalid)
{
    const auto face = MakeFace(rPolygon);
    const auto other = MakeFace(rOther);
    const Vec normalVec{0, 0, 1};
    using Segmentation = ExactMortarIntegrationUtility<3, 4, TBelong>;
    Segmentation utility(2);
    bool passed = true;
    for (const bool swap : {false, true}) {
        const auto& slave = swap ? *other : *face;
        const auto& master = swap ? *face : *other;
        typename Segmentation::ConditionArrayListType cells;
        const bool overlap = utility.GetExactIntegration(slave, normalVec, master, normalVec, cells);
        double area = 0.0;
        for (const auto& r_cell : cells) {
            Vec a, b, c, cross;
            slave.GlobalCoordinates(a, r_cell[0]);
            slave.GlobalCoordinates(b, r_cell[1]);
            slave.GlobalCoordinates(c, r_cell[2]);
            MathUtils<double>::CrossProduct(cross, b-a, c-a);
            area += 0.5 * norm_2(cross);
        }
        std::cout << "segmentation," << Name << ',' << TBelong << ',' << swap << ','
                  << overlap << ',' << cells.size() << ',' << area << '\n';
        if (Invalid) {
            passed &= !overlap && cells.empty();
        }
    }
    return passed;
}

int Focused(bool RequireDirect)
{
    std::cout << "query,reversed,cyclic_shift,zero_factor,expected,inside_mask,inverse_calls\n";
    const std::array<Vec, 4> square{{Vec{0,0,0}, Vec{2,0,0}, Vec{2,2,0}, Vec{0,2,0}}};
    bool passed = Check("inside", square, Vec{1,1,0}, true);
    passed &= Check("outside", square, Vec{3,1,0}, false);
    passed &= Check("edge", square, Vec{0,1,0}, true);
    passed &= Check("corner", square, Vec{2,2,0}, true);
    passed &= Check("edge-extension", square, Vec{0,3,0}, false);

    const std::array<Vec, 4> diamond{{Vec{0,0,0}, Vec{1,1,0}, Vec{0,2,0}, Vec{-1,1,0}}};
    const Vec one_ulp_outsideVec{0.5, std::nextafter(0.5, 0.0), 0.0};
    passed &= Check("near-edge-factor-one", diamond, one_ulp_outsideVec, true);
    passed &= Check("near-edge-factor-zero", diamond, one_ulp_outsideVec, false, 0.0);
    passed &= Check("edge-factor-zero", diamond, Vec{0.5,0.5,0}, true, 0.0);

    for (const double scale : Vec{0x1p-10, 0x1p10}) {
        const Vec offsetVec{0x1p20, -0x1p20, 0.0};
        auto polygon = square;
        for (auto& r_vertex : polygon) {
            r_vertex = r_vertex * scale + offsetVec;
        }
        const bool small = scale < 1;
        passed &= Check(small ? "scaled-down-offset-edge" : "scaled-up-offset-edge",
                        polygon, Vec{0,1,0}*scale + offsetVec, true);
        passed &= Check(small ? "scaled-down-offset-outside" : "scaled-up-offset-outside",
                        polygon, Vec{3,1,0}*scale + offsetVec, false);
    }
    const std::array<Vec, 4> nearly_collinear{{Vec{0,0,0}, Vec{1,-0x1p-50,0}, Vec{2,0,0}, Vec{0,2,0}}};
    passed &= Check("nearly-collinear-inside", nearly_collinear, Vec{0.25,0.25,0}, true);
    passed &= Check("nearly-collinear-outside", nearly_collinear, Vec{1,-0x1p-40,0}, false);
    passed &= Check("nearly-collinear-corner", nearly_collinear, Vec{1,-0x1p-50,0}, true);
    const std::array<Vec, 4> thin{{Vec{0,0,0}, Vec{1,0,0}, Vec{1,0x1p-31,0}, Vec{0,0x1p-31,0}}};
    passed &= Check("thin-inside", thin, Vec{0.5,0x1p-32,0}, true);
    passed &= Check("thin-outside", thin, Vec{0.5,0x1p-30,0}, false);

    const std::array<Vec, 4> concave{{Vec{0,0,0}, Vec{2,0,0}, Vec{0.5,0.5,0}, Vec{0,2,0}}};
    passed &= Check("concave-lobe", concave, Vec{1,0.125,0}, true);
    passed &= Check("concave-other-lobe", concave, Vec{0.125,1,0}, true);
    passed &= Check("concave-notch", concave, Vec{1,1,0}, false);
    passed &= Check("concave-diagonal", concave, Vec{0.25,0.25,0}, true);
    passed &= Check("concave-reflex-corner", concave, Vec{0.5,0.5,0}, true);
    const std::array<Vec, 4> bow_tie{{Vec{0,0,0}, Vec{2,2,0}, Vec{0,2,0}, Vec{2,0,0}}};
    passed &= Check("self-intersecting", bow_tie, Vec{1,1,0}, false);
    const std::array<Vec, 4> collapsed{{Vec{0,0,0}, Vec{1,0,0}, Vec{2,0,0}, Vec{3,0,0}}};
    passed &= Check("collinear", collapsed, Vec{1,0,0}, false);
    const std::array<Vec, 4> repeated{{Vec{0,0,0}, Vec{2,0,0}, Vec{2,0,0}, Vec{0,2,0}}};
    passed &= Check("repeated-vertex", repeated, Vec{0.5,0.5,0}, false);

    const auto [captured, exterior] = CapturedProjection();
    std::array<Vec, 4> vertices;
    for (unsigned i = 0; i < 4; ++i) {
        vertices[i] = captured[i].Coordinates();
    }
    passed &= Check("captured-no-real-inverse", vertices, exterior.Coordinates(), false);
    std::cout << "segmentation,fixture,belong,swapped,intersection,cells,area\n";
    for (const auto& [name, polygon] : std::array{
             std::pair{"concave", concave}, std::pair{"self-intersecting", bow_tie},
             std::pair{"collinear", collapsed}, std::pair{"repeated-vertex", repeated}}) {
        const bool invalid = std::string_view(name) != "concave";
        passed &= ObserveSegmentation<false>(name, polygon, square, invalid);
        passed &= ObserveSegmentation<true>(name, polygon, square, invalid);
    }
    return RequireDirect && !passed ? 1 : 0;
}

template<class TCall>
void Measure(std::string_view Name, unsigned Iterations, unsigned QueriesPerCall, TCall Call)
{
    std::size_t checksum = 0;
    for (unsigned i = 0; i < 1024; ++i) {
        checksum += Call(i);
    }
    const auto begin = std::chrono::steady_clock::now();
    for (unsigned i = 0; i < Iterations; ++i) {
        checksum += Call(i);
    }
    const auto end = std::chrono::steady_clock::now();
    const auto elapsed = std::chrono::duration<double, std::nano>(end - begin).count();
    std::cout << Name << ',' << Iterations << ',' << QueriesPerCall << ','
              << elapsed / (Iterations * QueriesPerCall) << ',' << checksum << '\n';
}

void Benchmark()
{
    auto [quad, exterior] = CapturedProjection();
    Membership membership(1.0);
    const auto membership_case = [&](std::string_view name, unsigned iterations, const auto& make_query) {
        std::vector<Quad> batches;
        for (unsigned i = 0; i < 32; ++i) {
            std::array<Vec, 4> batch;
            for (unsigned j = 0; j < 4; ++j) {
                batch[j] = make_query(4*i+j);
            }
            batches.emplace_back(Points(batch));
        }
        Measure(name, iterations, 4, [&](unsigned i) {
            return membership.Classify(quad, batches[i % batches.size()]);
        });
    };
    const auto mapped = [&](double xi, double eta) {
        Vec point;
        quad.GlobalCoordinates(point, Vec{xi, eta, 0.0});
        return point;
    };
    membership_case("interior", 100000, [&](unsigned i) { return mapped(0.005*i-0.3, 0.2); });
    membership_case("exterior-real-inverse", 100000, [&](unsigned i) { return mapped(1.125+0.001*i, 0.25); });
    membership_case("exterior-no-real-inverse", 30000, [&](unsigned i) {
        Vec point = exterior.Coordinates();
        point[0] += 1e-8 * i;
        return point;
    });
    membership_case("boundary", 100000, [&](unsigned i) { return mapped(0.01*i-0.65, 1.0); });

    const std::array<Vec, 4> square{{Vec{0,0,0}, Vec{2,0,0}, Vec{2,2,0}, Vec{0,2,0}}};
    auto clipped = square;
    auto inside = square;
    for (unsigned i = 0; i < 4; ++i) {
        clipped[i] += Vec{0.75,0.25,0};
        inside[i] = square[i]*0.5 + Vec{0.5,0.5,0};
    }
    const auto segmentation_case = [&](std::string_view name, unsigned iterations, const auto& rSlave,
        const auto& rMaster, const Vec& rSlaveNormal, const Vec& rMasterNormal) {
        const auto slave = MakeFace(rSlave);
        const auto master = MakeFace(rMaster);
        Utility utility(2);
        Utility::ConditionArrayListType cells;
        Measure(name, iterations, 1, [&](unsigned) {
            const bool overlap = utility.GetExactIntegration(*slave, rSlaveNormal, *master, rMasterNormal, cells);
            return cells.size() + overlap;
        });
    };
    const Vec normalVec{0, 0, 1};
    segmentation_case("segmentation-contained", 40000, square, inside, normalVec, normalVec);
    segmentation_case("segmentation-clipped", 40000, square, clipped, normalVec, normalVec);
    segmentation_case("segmentation-curved", 20000, Slave, Master, SlaveNormalVec, MasterNormalVec);
}
}

int main(int argc, char** argv)
{
    std::cout << std::setprecision(17);
    const std::string_view mode = argc > 1 ? argv[1] : "";
    if (mode == "--benchmark") {
        Benchmark();
        return 0;
    }
    return Focused(mode == "--require-direct");
}
