// Test-only affine section. Instances share an observation log, with no material history.
#include <array>
#include <memory>
#include <string>
#include <vector>

#include "includes/constitutive_law.h"
#include "includes/element.h"
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"

namespace {
using Kratos::ConstitutiveLaw;
using Kratos::Matrix;
using Kratos::Vector;
using Row = std::array<double, 8>;

struct Observation {
    std::string action;
    bool provided;
    bool stress;
    bool tangent;
    Row strain;
};

struct Trace {
    std::vector<Observation> rows;
};

class AffineSection final : public ConstitutiveLaw {
public:
    AffineSection(const std::array<Row, 8>& tangent, const Row& offset, std::shared_ptr<Trace> trace)
        : mTangent(8, 8), mOffset(8), mpTrace(std::move(trace))
    {
        for (std::size_t i = 0; i < 8; ++i) {
            mOffset[i] = offset[i];
            for (std::size_t j = 0; j < 8; ++j) {
                mTangent(i, j) = tangent[i][j];
            }
        }
    }

    Pointer Clone() const override
    {
        return Kratos::make_shared<AffineSection>(*this);
    }

    std::size_t GetStrainSize() const override { return 8; }
    std::size_t WorkingSpaceDimension() override { return 3; }
    bool RequiresInitializeMaterialResponse() override { return false; }
    bool RequiresFinalizeMaterialResponse() override { return true; }

    void CalculateMaterialResponseCauchy(Parameters& values) override
    {
        Observe("response", values);
        const auto& flags = values.GetOptions();
        if (flags.Is(COMPUTE_STRESS)) {
            values.GetStressVector() = prod(mTangent, values.GetStrainVector()) + mOffset;
        }
        if (flags.Is(COMPUTE_CONSTITUTIVE_TENSOR)) {
            values.GetConstitutiveMatrix() = mTangent;
        }
    }

    void FinalizeMaterialResponseCauchy(Parameters& values) override
    {
        Observe("finalize", values);
    }

    double& CalculateValue(Parameters& values, const Kratos::Variable<double>& variable, double& value) override
    {
        Observe(variable.Name(), values);
        value = values.GetStrainVector()[0];
        return value;
    }

private:
    void Observe(const std::string& action, Parameters& values)
    {
        const auto& flags = values.GetOptions();
        Observation row{action, flags.Is(USE_ELEMENT_PROVIDED_STRAIN), flags.Is(COMPUTE_STRESS),
                        flags.Is(COMPUTE_CONSTITUTIVE_TENSOR), {}};
        const auto& strain = values.GetStrainVector();
        KRATOS_ERROR_IF(strain.size() != row.strain.size()) << "Expected an eight-component element strain.";
        for (std::size_t i = 0; i < strain.size(); ++i) {
            row.strain[i] = strain[i];
        }
        mpTrace->rows.push_back(row);
    }

    Matrix mTangent;
    Vector mOffset;
    std::shared_ptr<Trace> mpTrace;
};
}

PYBIND11_MODULE(task07ba_element_probe, module)
{
    namespace py = pybind11;
    py::class_<Observation>(module, "Observation")
        .def_readonly("action", &Observation::action)
        .def_readonly("provided", &Observation::provided)
        .def_readonly("stress", &Observation::stress)
        .def_readonly("tangent", &Observation::tangent)
        .def_readonly("strain", &Observation::strain);
    py::class_<Trace, std::shared_ptr<Trace>>(module, "Trace")
        .def(py::init<>())
        .def("take", [](Trace& trace) {
            std::vector<Observation> rows;
            rows.swap(trace.rows);
            return rows;
        });
    module.def("make_section", [](const std::array<Row, 8>& tangent, const Row& offset, std::shared_ptr<Trace> trace)
        -> ConstitutiveLaw::Pointer {
        return Kratos::make_shared<AffineSection>(tangent, offset, std::move(trace));
    });
    module.def("finalize_step", [](Kratos::Element& element, const Kratos::ProcessInfo& info) {
        element.FinalizeSolutionStep(info);
    });
    module.def("finalize_iteration", [](Kratos::Element& element, const Kratos::ProcessInfo& info) {
        element.FinalizeNonLinearIteration(info);
    });
    module.def("lhs", [](Kratos::Element& element, const Kratos::ProcessInfo& info) {
        Matrix value;
        element.CalculateLeftHandSide(value, info);
    });
    module.def("rhs", [](Kratos::Element& element, const Kratos::ProcessInfo& info) {
        Vector value;
        element.CalculateRightHandSide(value, info);
    });
}
