#include <iomanip>
#include <limits>
#include <sstream>
#include <omp.h>

#include "includes/model_part.h"
#include "includes/stream_serializer.h"
#include "includes/cfd_variables.h"
#include "custom_strategies/custom_schemes/structural_mechanics_static_scheme.h"
#include "custom_utilities/shell_utilities.h"
#include "custom_utilities/shellq4_local_coordinate_system.hpp"
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"
#include "spaces/ublas_space.h"

namespace {
using namespace Kratos;
using Sparse = UblasSpace<double, CompressedMatrix, Vector>;
using Dense = UblasSpace<double, Matrix, Vector>;
using StaticScheme = StructuralMechanicsStaticScheme<Sparse, Dense>;

std::string Snapshot(const ModelPart& model_part)
{
    StreamSerializer serializer(Serializer::SERIALIZER_TRACE_ERROR);
    auto& stream = *static_cast<std::stringstream*>(serializer.pGetBuffer());
    stream << std::setprecision(std::numeric_limits<double>::max_digits10);
    serializer.save("ShellVerification", model_part);
    return stream.str();
}

std::string EnhancedTrace(const ModelPart& part)
{
    const auto text = Snapshot(part);
    const auto start = text.find("\"EAS\"\n");
    const auto end = text.find("\"ConstitutiveLawVector\"\n", start);
    KRATOS_ERROR_IF(start == std::string::npos || end == std::string::npos)
        << "Missing serializer markers for the verification fixture";
    return text.substr(start, end - start);
}

struct CallbackTrace {
    int number;
    std::string before;
    std::string after;
    std::vector<double> assembled_displacement;
    std::vector<double> updated_displacement;
    std::vector<std::vector<double>> local_eas;
};

class ObservedScheme : public StaticScheme {
    std::vector<double> mAssembledDisplacement;
    std::vector<std::vector<double>> mLocalEAS;

public:
    using StaticScheme::StaticScheme;
    std::vector<CallbackTrace> callbacks;

    void CalculateSystemContributions(Element& element, Matrix& lhs, Vector& rhs,
                                      Element::EquationIdVectorType& ids,
                                      const ProcessInfo& info) override
    {
        StaticScheme::CalculateSystemContributions(element, lhs, rhs, ids, info);
        Vector u;
        element.GetValuesVector(u, 0);
        mAssembledDisplacement.assign(u.begin(), u.end());
        mLocalEAS.clear();
        const auto& variables = KratosComponents<Variable<Vector>>::GetComponents();
        const auto eas = variables.find("MITC4_EAS_ACCEPTANCE");
        if (eas != variables.end()) {
            std::vector<Vector> data;
            element.CalculateOnIntegrationPoints(*eas->second, data, info);
            for (const auto& row : data) {
                mLocalEAS.emplace_back(row.begin(), row.end());
            }
        }
    }

    void FinalizeNonLinIteration(ModelPart& part, CompressedMatrix& mat, Vector& dx,
                                 Vector& rhs) override
    {
        KRATOS_ERROR_IF(part.NumberOfElements() != 1) << "Expected one MITC4 element";
        const auto before = EnhancedTrace(part);
        StaticScheme::FinalizeNonLinIteration(part, mat, dx, rhs);
        Vector u;
        part.ElementsBegin()->GetValuesVector(u, 0);
        callbacks.push_back({part.GetProcessInfo()[NL_ITERATION_NUMBER], before,
                             EnhancedTrace(part), mAssembledDisplacement, {u.begin(), u.end()}, mLocalEAS});
    }
};
}

PYBIND11_MODULE(task07bc1_trace, module)
{
    namespace py = pybind11;
    py::class_<CallbackTrace>(module, "Callback")
        .def_readonly("number", &CallbackTrace::number)
        .def_readonly("before", &CallbackTrace::before)
        .def_readonly("after", &CallbackTrace::after)
        .def_readonly("assembled_displacement", &CallbackTrace::assembled_displacement)
        .def_readonly("updated_displacement", &CallbackTrace::updated_displacement)
        .def_readonly("local_eas", &CallbackTrace::local_eas);
    py::class_<ObservedScheme, Scheme<Sparse, Dense>, std::shared_ptr<ObservedScheme>>(
            module, "ObservedScheme")
        .def(py::init<Parameters>())
        .def_readonly("callbacks", &ObservedScheme::callbacks);
    module.def("snapshot", [](const Kratos::ModelPart& model_part) {
        return py::bytes(Snapshot(model_part));
    });
    module.def("surface_geometry", [](const Element& element) {
        const auto& geom = element.GetGeometry();
        const ShellQ4_LocalCoordinateSystem frame(geom[0].GetInitialPosition(),
            geom[1].GetInitialPosition(), geom[2].GetInitialPosition(), geom[3].GetInitialPosition());
        Matrix rotation(24, 24);
        frame.ComputeTotalRotationMatrix(rotation);
        std::vector<double> weights;
        for (std::size_t i = 0; i < geom.IntegrationPointsNumber(); ++i) {
            ShellUtilities::JacobianOperator jac;
            jac.Calculate(frame, geom.ShapeFunctionLocalGradient(i));
            weights.push_back(jac.Determinant() * geom.IntegrationPoints()[i].Weight());
        }
        std::vector<std::vector<double>> axes;
        for (std::size_t i = 0; i < 3; ++i) {
            axes.push_back({rotation(i, 0), rotation(i, 1), rotation(i, 2)});
        }
        return py::make_tuple(axes, weights);
    });
    module.def("initialize", [](Kratos::Element& element, const Kratos::ProcessInfo& info) {
        element.Initialize(info);
    });
    module.def("begin_step", [](Kratos::Element& element, const Kratos::ProcessInfo& info) {
        element.InitializeSolutionStep(info);
    });
    module.def("finalize_iteration", [](Kratos::Element& element, const Kratos::ProcessInfo& info) {
        element.FinalizeNonLinearIteration(info);
    });
    module.def("finalize_step", [](Kratos::Element& element, const Kratos::ProcessInfo& info) {
        element.FinalizeSolutionStep(info);
    });
}
