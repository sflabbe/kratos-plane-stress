// Read-only, full-precision access to the existing Kratos restart trace.
#include <iomanip>
#include <limits>
#include <sstream>

#include "includes/model_part.h"
#include "includes/stream_serializer.h"
#include "custom_elements/shell_elements/cs_dsg3_thick_shell_element_3D3N.h"
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"

namespace {
template<bool TCorotational>
auto TriangleStrains(Kratos::Element& element, bool include_drilling)
{
    using namespace Kratos;
    auto& shell = dynamic_cast<CSDSG3ThickShellElement3D3N<TCorotational>&>(element);
    typename CSDSG3ThickShellElement3D3N<TCorotational>::bounded_3_matrix frame;
    shell.CalculateRotationMatrixGlobalToLocal(frame, true);
    const auto& geom = shell.GetGeometry();
    array_1d<double, 3> zero = ZeroVector(3);
    array_1d<double, 3> a = prod(frame, geom[1].GetInitialPosition() - geom[0].GetInitialPosition());
    array_1d<double, 3> b = prod(frame, geom[2].GetInitialPosition() - geom[0].GetInitialPosition());
    const double area = shell.CalculateArea(zero, a, b);
    Vector nodal_values(18);
    shell.GetNodalValuesVector(nodal_values, frame);
    if (!include_drilling) {
        for (std::size_t node = 0; node < 3; ++node) {
            nodal_values(6 * node + 5) = 0.0;
        }
    }
    Matrix bending_shear(8, 18);
    shell.CalculateSmoothedBendingShearB(bending_shear, area, zero, a, b);
    std::vector<std::vector<double>> strains;
    for (const auto& point : shell.CustomTriangleAreaCoordinatesQuadrature(area)) {
        Matrix membrane(8, 18);
        shell.CalculateBmTriangle(membrane, area, zero, a, b, point.X(), point.Y(), point.Z());
        Vector q = prod(membrane + bending_shear, nodal_values);
        strains.emplace_back(q.begin(), q.end());
    }
    return strains;
}
}

PYBIND11_MODULE(task06a1_trace, module)
{
    module.def("snapshot", [](const Kratos::ModelPart& model_part) {
        Kratos::StreamSerializer serializer(Kratos::Serializer::SERIALIZER_TRACE_ERROR);
        auto& stream = *static_cast<std::stringstream*>(serializer.pGetBuffer());
        stream << std::setprecision(std::numeric_limits<double>::max_digits10);
        serializer.save("ShellVerification", model_part);
        return pybind11::bytes(stream.str());
    });
    module.def("triangle_strains", [](Kratos::Element& element, bool corotational, bool include_drilling) {
        return corotational ? TriangleStrains<true>(element, include_drilling)
                            : TriangleStrains<false>(element, include_drilling);
    });
}
