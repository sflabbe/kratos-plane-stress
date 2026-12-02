// Access virtual native interfaces and serialize element state for verification.
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <utility>
#include <vector>
#include <omp.h>

#include "includes/condition.h"
#include "includes/element.h"
#include "includes/stream_serializer.h"
#include "custom_strategies/custom_convergencecriterias/residual_displacement_and_other_dof_criteria.h"
#include "linear_solvers/skyline_lu_factorization_solver.h"
#include "spaces/ublas_space.h"
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"

namespace {
using namespace Kratos;
using Sparse = UblasSpace<double, CompressedMatrix, Vector>;
using Dense = UblasSpace<double, Matrix, Vector>;
using Criteria = ResidualDisplacementAndOtherDoFCriteria<Sparse, Dense>;
using Skyline = SkylineLUFactorizationSolver<Sparse, Dense>;

struct Iteration {
    int number;
    double residual_force;
    double residual_moment;
    double du;
    double dr;
    bool converged;
};

class ObservedCriteria : public Criteria {
public:
    using Criteria::Criteria;
    std::vector<Iteration> iterations;

    void InitializeSolutionStep(ModelPart& part, DofsArrayType& dofs,
                                const CompressedMatrix& A, const Vector& dx,
                                const Vector& rhs) override
    {
        Criteria::InitializeSolutionStep(part, dofs, A, dx, rhs);
        iterations.clear();
    }

    bool PostCriteria(ModelPart& part, DofsArrayType& dofs, const CompressedMatrix& A,
                      const Vector& dx, const Vector& rhs) override
    {
        const bool ok = Criteria::PostCriteria(part, dofs, A, dx, rhs);
        double residual_force2 = 0.0, residual_moment2 = 0.0, du2 = 0.0, dr2 = 0.0;
        for (const auto& dof : dofs) {
            if (dof.IsFixed()) continue;
            const auto eq = dof.EquationId();
            const auto key = dof.GetVariable().Key();
            if (key == ROTATION_X.Key() || key == ROTATION_Y.Key() || key == ROTATION_Z.Key()) {
                residual_moment2 += rhs[eq] * rhs[eq];
                dr2 += dx[eq] * dx[eq];
            } else {
                residual_force2 += rhs[eq] * rhs[eq];
                du2 += dx[eq] * dx[eq];
            }
        }
        iterations.push_back({part.GetProcessInfo()[NL_ITERATION_NUMBER], std::sqrt(residual_force2),
                              std::sqrt(residual_moment2), std::sqrt(du2), std::sqrt(dr2), ok});
        return ok;
    }
};

class ObservedSkyline : public Skyline {
public:
    unsigned calls = 0;
    bool Solve(CompressedMatrix& A, Vector& x, Vector& b) override
    {
        ++calls;
        return Skyline::Solve(A, x, b);
    }
};
}

PYBIND11_MODULE(taskc01b_native, module)
{
    using namespace Kratos;
    namespace py = pybind11;
    py::class_<Iteration>(module, "Iteration")
        .def_readonly("number", &Iteration::number)
        .def_readonly("residual_force", &Iteration::residual_force)
        .def_readonly("residual_moment", &Iteration::residual_moment)
        .def_readonly("du", &Iteration::du)
        .def_readonly("dr", &Iteration::dr)
        .def_readonly("converged", &Iteration::converged);
    py::class_<ObservedCriteria, Criteria, std::shared_ptr<ObservedCriteria>>(module, "Criteria")
        .def(py::init<double, double>())
        .def_readonly("iterations", &ObservedCriteria::iterations);
    py::class_<ObservedSkyline, Skyline, std::shared_ptr<ObservedSkyline>>(module, "Skyline")
        .def(py::init<>())
        .def_readonly("calls", &ObservedSkyline::calls);
    module.def("values", [](const Condition& condition, int step) {
        Vector values;
        condition.GetValuesVector(values, step);
        return std::vector<double>(values.begin(), values.end());
    });
    module.def("local", [](Condition& condition, const ProcessInfo& info, bool combined) {
        Matrix lhs;
        Vector rhs;
        if (combined) {
            condition.CalculateLocalSystem(lhs, rhs, info);
        } else {
            condition.CalculateLeftHandSide(lhs, info);
            condition.CalculateRightHandSide(rhs, info);
        }
        std::vector<std::vector<double>> entries(lhs.size1(), std::vector<double>(lhs.size2()));
        for (std::size_t row = 0; row < lhs.size1(); ++row) {
            for (std::size_t col = 0; col < lhs.size2(); ++col) {
                entries[row][col] = lhs(row, col);
            }
        }
        return std::make_pair(entries, std::vector<double>(rhs.begin(), rhs.end()));
    });
    module.def("clone", [](const Condition& condition) {
        condition.Clone(condition.Id() + 1000, condition.GetGeometry().Points());
    });
    module.def("finalize_condition", [](Condition& condition, const ProcessInfo& info) {
        condition.FinalizeSolutionStep(info);
    });
    module.def("condition_snapshot", [](const Condition& condition) {
        StreamSerializer serializer;
        serializer.save("ContactVerification", condition);
    });
    module.def("element_snapshot", [](const Element& element) {
        StreamSerializer serializer(Serializer::SERIALIZER_TRACE_ERROR);
        auto& stream = *static_cast<std::stringstream*>(serializer.pGetBuffer());
        stream << std::setprecision(std::numeric_limits<double>::max_digits10);
        serializer.save("ShellVerification", element);
        return pybind11::bytes(stream.str());
    });
}
