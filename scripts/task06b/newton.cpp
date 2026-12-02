// Observation of the production criterion and Skyline solver without changing their decisions.
#include <chrono>
#include <cmath>
#include <vector>
#include <omp.h>

#include "linear_solvers/skyline_lu_factorization_solver.h"
#include "solving_strategies/convergencecriterias/residual_criteria.h"
#include "spaces/ublas_space.h"
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"

namespace {
using namespace Kratos;
using Sparse = UblasSpace<double, CompressedMatrix, Vector>;
using Dense = UblasSpace<double, Matrix, Vector>;
using Clock = std::chrono::steady_clock;
using Criteria = ResidualCriteria<Sparse, Dense>;
using Skyline = SkylineLUFactorizationSolver<Sparse, Dense>;

struct Iteration {
    int number;
    double residual;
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
        iterations.push_back({0, FreeNorm(dofs, rhs), 0.0, 0.0, false});
    }

    bool PostCriteria(ModelPart& part, DofsArrayType& dofs, const CompressedMatrix& A,
                      const Vector& dx, const Vector& rhs) override
    {
        const bool converged = Criteria::PostCriteria(part, dofs, A, dx, rhs);
        double du2 = 0.0;
        double dr2 = 0.0;
        for (const auto& dof : dofs) {
            if (dof.IsFixed()) continue;
            const double value = dx[dof.EquationId()];
            const auto key = dof.GetVariable().Key();
            if (key == ROTATION_X.Key() || key == ROTATION_Y.Key() || key == ROTATION_Z.Key()) {
                dr2 += value * value;
            } else {
                du2 += value * value;
            }
        }
        iterations.push_back({part.GetProcessInfo()[NL_ITERATION_NUMBER], FreeNorm(dofs, rhs),
                              std::sqrt(du2), std::sqrt(dr2), converged});
        return converged;
    }

private:
    static double FreeNorm(const DofsArrayType& dofs, const Vector& values)
    {
        double squared = 0.0;
        for (const auto& dof : dofs) {
            if (dof.IsFree()) {
                const double value = values[dof.EquationId()];
                squared += value * value;
            }
        }
        return std::sqrt(squared);
    }
};

class ObservedSkyline : public Skyline {
public:
    unsigned calls = 0;
    double seconds = 0.0;

    bool Solve(CompressedMatrix& A, Vector& x, Vector& b) override
    {
        ++calls;
        const auto start = Clock::now();
        const bool ok = Skyline::Solve(A, x, b);
        seconds += std::chrono::duration<double>(Clock::now() - start).count();
        return ok;
    }
};
}

PYBIND11_MODULE(task06b_newton, module)
{
    namespace py = pybind11;
    py::class_<Iteration>(module, "Iteration")
        .def_readonly("number", &Iteration::number)
        .def_readonly("residual", &Iteration::residual)
        .def_readonly("du", &Iteration::du)
        .def_readonly("dr", &Iteration::dr)
        .def_readonly("converged", &Iteration::converged);
    py::class_<ObservedCriteria, Criteria, std::shared_ptr<ObservedCriteria>>(module, "Criteria")
        .def(py::init<double, double>())
        .def_readonly("iterations", &ObservedCriteria::iterations);
    py::class_<ObservedSkyline, Skyline, std::shared_ptr<ObservedSkyline>>(module, "Skyline")
        .def(py::init<>())
        .def_readonly("calls", &ObservedSkyline::calls)
        .def_readonly("seconds", &ObservedSkyline::seconds);
}
