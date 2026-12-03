// Task 07b-B verification-only probe.
//
// It qualifies three things that cannot be observed from Python:
//
//  * section-level atomic finalization under deterministic injected failures,
//  * the exact number of inner material integrations per response type,
//  * preservation of caller-owned output buffers for stress-only, tangent-only
//    and no-output requests.
//
// The failure injectors are test-only subclasses of PlaneStressJ2Projected5DLaw.
// The section accepts them because its homogeneous sub-property gate is a
// dynamic type check against that law, so no production failure switch and no
// relaxation of the qualified inner-law restriction is introduced.
//
// Candidate layers are finalized in ascending thickness-index order and their
// committed diagnostics are read immediately afterwards, so the n-th injected
// call corresponds to thickness point n. The probe asserts that ordering by
// construction of the section state, not by reading internal section members.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "geometries/triangle_3d_3.h"
#include "includes/kernel.h"
#include "includes/model_part.h"
#include "includes/process_info.h"
#include "includes/properties.h"
#include "includes/variables.h"

#include "constitutive_laws_application.h"
#include "shell_constitutive_laws_application.h"
#include "shell_constitutive_laws_application_variables.h"
#include "structural_mechanics_application.h"

#include "custom_constitutive/plane_stress_j2_projected_5d_law.h"
#include "custom_constitutive/structural_elements_constitutive_laws/thickness_integrated_isotropic_constitutive_law.h"
#include "custom_constitutive/thickness_integrated_plane_stress_j2_projected_5d_section_law.h"

namespace Kratos
{
namespace
{

using Section = ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw;
using SectionState = Section::State;
using Target = std::array<double, 8>;

constexpr double E = 210000.0;
constexpr double Nu = 0.30;
constexpr double Fy = 235.0;
constexpr double Thickness = 2.0;
constexpr std::size_t Points = 17;
constexpr double StressPoison = -777.0;
constexpr double TangentPoison = -999.0;

enum class Failure
{
    None,
    Finalize,
    Diagnose
};

struct Plan
{
    Failure mode = Failure::None;
    int target = -1;
    int finalize_calls = 0;
    int diagnose_calls = 0;
    bool armed = false;
};

Plan& Injection()
{
    static Plan plan;
    return plan;
}

long& Integrations()
{
    static long value = 0;
    return value;
}

/// Test-only inner law: identical physics, plus deterministic failure injection
/// and response counting. Every instance is a private copy created by Clone().
class MockLayerLaw : public PlaneStressJ2Projected5DLaw
{
public:
    ConstitutiveLaw::Pointer Clone() const override
    {
        return Kratos::make_shared<MockLayerLaw>(*this);
    }

    void CalculateMaterialResponseCauchy(Parameters& rValues) override
    {
        ++Integrations();
        PlaneStressJ2Projected5DLaw::CalculateMaterialResponseCauchy(rValues);
    }

    void FinalizeMaterialResponseCauchy(Parameters& rValues) override
    {
        Plan& r_plan = Injection();
        const int index = r_plan.finalize_calls++;
        if (r_plan.armed && r_plan.mode == Failure::Finalize && r_plan.target == index) {
            KRATOS_ERROR << "task07bb verification-only failure: candidate layer " << index
                         << " finalization" << std::endl;
        }
        PlaneStressJ2Projected5DLaw::FinalizeMaterialResponseCauchy(rValues);
    }

    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override
    {
        Plan& r_plan = Injection();
        const int index = r_plan.diagnose_calls++;
        if (r_plan.armed && r_plan.mode == Failure::Diagnose && r_plan.target == index) {
            KRATOS_ERROR << "task07bb verification-only failure: committed diagnostic of candidate "
                         << "layer " << index << std::endl;
        }
        return PlaneStressJ2Projected5DLaw::GetValue(rVariable, rValue);
    }
};

/// One initialized section at one surface point, driven only through the public
/// constitutive-law interface.
class Driver
{
public:
    explicit Driver(bool UseMock, std::size_t LayerCount = Points, bool Legacy = false)
    {
        mpModel = std::make_unique<Model>();
        ModelPart& r_model_part = mpModel->CreateModelPart("Section");
        r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 3);
        mNodes.push_back(r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0));
        mNodes.push_back(r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0));
        mNodes.push_back(r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0));
        mpGeometry = std::make_unique<Triangle3D3<Node>>(mNodes[0], mNodes[1], mNodes[2]);

        mpParent = r_model_part.CreateNewProperties(1);
        mpParent->SetValue(THICKNESS, Thickness);
        mpParent->SetValue(SHELL_CL_SECTION_THICKNESS_POINTS, static_cast<int>(LayerCount));
        if (Legacy) {
            Parameters settings(R"({"thickness_integration_points": )" +
                                std::to_string(LayerCount) + "}");
            mpParent->SetValue(CONSTITUTIVE_LAW,
                KratosComponents<ConstitutiveLaw>::Get(
                    "ThicknessIntegratedIsotropicConstitutiveLaw").Create(settings));
        } else {
            mpParent->SetValue(CONSTITUTIVE_LAW, make_shared<Section>());
        }

        mpInner = r_model_part.CreateNewProperties(2);
        mpInner->SetValue(YOUNG_MODULUS, E);
        mpInner->SetValue(POISSON_RATIO, Nu);
        mpInner->SetValue(YIELD_STRESS, Fy);
        mpInner->SetValue(CONSTITUTIVE_LAW, UseMock
            ? ConstitutiveLaw::Pointer(make_shared<MockLayerLaw>())
            : KratosComponents<ConstitutiveLaw>::Get(Legacy ? "PlaneStressJ2ProjectedLaw"
                                                           : "PlaneStressJ2Projected5DLaw")
                  .Clone());
        mpParent->AddSubProperties(mpInner);

        mpLaw = mpParent->GetValue(CONSTITUTIVE_LAW)->Clone();
        mpLaw->InitializeMaterial(*mpParent, *mpGeometry,
                                  Legacy ? Vector(3, 1.0 / 3.0) : Vector());
        mpSection = Legacy ? nullptr : std::static_pointer_cast<Section>(mpLaw);

        mStrain = Vector(8, 0.0);
        mStress = Vector(8, 0.0);
        mTangent = Matrix(8, 8, 0.0);
        mShape = Vector();
        mpParameters = std::make_unique<ConstitutiveLaw::Parameters>(
            *mpGeometry, *mpParent, r_model_part.GetProcessInfo());
        mpParameters->SetStrainVector(mStrain);
        mpParameters->SetStressVector(mStress);
        mpParameters->SetConstitutiveMatrix(mTangent);
        mpParameters->SetShapeFunctionsValues(mShape);
        SetOptions(true, true);
    }

    void SetTarget(const Target& rTarget)
    {
        for (std::size_t i = 0; i < 8; ++i) {
            mStrain[i] = rTarget[i];
        }
    }

    void SetOptions(bool Stress, bool Tangent)
    {
        Flags& r_options = mpParameters->GetOptions();
        r_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        r_options.Set(ConstitutiveLaw::COMPUTE_STRESS, Stress);
        r_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, Tangent);
    }

    void Respond(const Target& rTarget, bool Stress, bool Tangent)
    {
        SetTarget(rTarget);
        SetOptions(Stress, Tangent);
        mpLaw->CalculateMaterialResponseCauchy(*mpParameters);
    }

    void Commit(const Target& rTarget)
    {
        SetTarget(rTarget);
        SetOptions(true, true);
        Injection().finalize_calls = 0;
        Injection().diagnose_calls = 0;
        mpLaw->FinalizeMaterialResponseCauchy(*mpParameters);
    }

    const SectionState& Committed() const { return mpSection->GetCommittedState(); }
    ConstitutiveLaw::Pointer Law() const { return mpLaw; }

    Vector& Stress() { return mStress; }
    Matrix& Tangent() { return mTangent; }
    Vector& Strain() { return mStrain; }

private:
    std::unique_ptr<Model> mpModel;
    std::vector<Node::Pointer> mNodes;
    std::unique_ptr<Triangle3D3<Node>> mpGeometry;
    Properties::Pointer mpParent;
    Properties::Pointer mpInner;
    ConstitutiveLaw::Pointer mpLaw;
    Section::Pointer mpSection;
    Vector mStrain;
    Vector mStress;
    Matrix mTangent;
    Vector mShape;
    std::unique_ptr<ConstitutiveLaw::Parameters> mpParameters;
};

/// Complete committed-state dump in exact hexadecimal floating point. It covers
/// every accepted-state field the section stores directly; the layer histories
/// themselves live in the owned layer laws, so a pointer-level serializer
/// snapshot is used for the registered production laws instead of the mocks.
std::string Snapshot(const SectionState& rState)
{
    std::ostringstream out;
    out << std::hexfloat << std::setprecision(0);
    out << rState.increments << "|" << rState.layers.size() << "|"
        << rState.layer_states.size() << "|";
    for (const double value : rState.strain) {
        out << value << ",";
    }
    out << "|";
    for (const double value : rState.resultant) {
        out << value << ",";
    }
    out << "|" << rState.direct_shear[0] << "," << rState.direct_shear[1]
        << "|" << rState.elastic_energy << "|" << rState.plastic_dissipation
        << "|" << rState.thickness_strain_mean << "|";
    for (const auto& r_layer : rState.layer_states) {
        for (const double value : r_layer.stress) {
            out << value << ",";
        }
        for (const double value : r_layer.plastic) {
            out << value << ",";
        }
        out << r_layer.alpha << "," << r_layer.dissipation << ","
            << r_layer.equivalent_stress << "," << r_layer.thickness_strain << ","
            << r_layer.corrections << ";";
    }
    return out.str();
}

double Difference(const SectionState& rLeft, const SectionState& rRight)
{
    double difference = 0.0;
    if (rLeft.layers.size() != rRight.layers.size() ||
        rLeft.layer_states.size() != rRight.layer_states.size()) {
        return 1.0e30;
    }
    const auto accumulate = [&difference](double left, double right) {
        difference = std::max(difference, std::abs(left - right));
    };
    for (std::size_t i = 0; i < rLeft.strain.size(); ++i) {
        accumulate(rLeft.strain[i], rRight.strain[i]);
        accumulate(rLeft.resultant[i], rRight.resultant[i]);
    }
    accumulate(rLeft.direct_shear[0], rRight.direct_shear[0]);
    accumulate(rLeft.direct_shear[1], rRight.direct_shear[1]);
    accumulate(rLeft.elastic_energy, rRight.elastic_energy);
    accumulate(rLeft.plastic_dissipation, rRight.plastic_dissipation);
    accumulate(rLeft.thickness_strain_mean, rRight.thickness_strain_mean);
    for (std::size_t i = 0; i < rLeft.layer_states.size(); ++i) {
        const auto& r_a = rLeft.layer_states[i];
        const auto& r_b = rRight.layer_states[i];
        for (std::size_t k = 0; k < r_a.stress.size(); ++k) {
            accumulate(r_a.stress[k], r_b.stress[k]);
        }
        for (std::size_t k = 0; k < r_a.plastic.size(); ++k) {
            accumulate(r_a.plastic[k], r_b.plastic[k]);
        }
        accumulate(r_a.alpha, r_b.alpha);
        accumulate(r_a.dissipation, r_b.dissipation);
        accumulate(r_a.equivalent_stress, r_b.equivalent_stress);
        accumulate(r_a.thickness_strain, r_b.thickness_strain);
    }
    return difference;
}

// Accepted plastic path: two increments with membrane, curvature and shear, so
// every thickness point carries a non-trivial committed history.
constexpr Target A1{1.2e-3, -0.3e-3, 0.5e-3, 1.1e-3, -0.2e-3, 0.3e-3, 1.5e-3, -0.7e-3};
constexpr Target A2{1.8e-3, -0.4e-3, 0.7e-3, 2.2e-3, -0.5e-3, 0.9e-3, 2.4e-3, -1.1e-3};
constexpr Target Rejected{2.6e-3, 0.2e-3, -0.6e-3, 3.1e-3, 0.4e-3, -1.2e-3, 1.9e-3, 1.3e-3};
constexpr Target Next{0.9e-3, 0.5e-3, 0.2e-3, 0.7e-3, -0.3e-3, 0.5e-3, 0.8e-3, -0.4e-3};
constexpr Target Final{2.2e-3, -0.7e-3, 0.9e-3, 2.8e-3, 0.6e-3, -0.4e-3, 2.6e-3, 0.2e-3};

struct Row
{
    std::vector<std::pair<std::string, std::string>> fields;
};

std::string Format(double value)
{
    std::ostringstream out;
    out << std::setprecision(17) << value;
    return out.str();
}

/// Single-line, quote-free rendering of a Kratos error message for CSV output.
std::string Sanitize(const std::string& rValue)
{
    std::string sanitized;
    for (const char character : rValue.substr(0, 240)) {
        if (character == '\n' || character == '\r') {
            sanitized += " | ";
        } else if (character == '"') {
            sanitized += '\'';
        } else {
            sanitized += character;
        }
    }
    return sanitized;
}

void Write(const std::string& rPath, const std::vector<std::string>& rHeader,
           const std::vector<Row>& rRows)
{
    std::ofstream file(rPath);
    if (!file) {
        KRATOS_ERROR << "cannot open " << rPath << std::endl;
    }
    for (std::size_t i = 0; i < rHeader.size(); ++i) {
        file << (i == 0 ? "" : ",") << rHeader[i];
    }
    file << "\n";
    for (const auto& r_row : rRows) {
        for (std::size_t i = 0; i < r_row.fields.size(); ++i) {
            file << (i == 0 ? "" : ",") << '"' << r_row.fields[i].second << '"';
        }
        file << "\n";
    }
}

/// Accepted-state baseline: two committed increments, then a snapshot.
std::string Establish(Driver& rDriver)
{
    rDriver.Commit(A1);
    rDriver.Commit(A2);
    return Snapshot(rDriver.Committed());
}

int Atomic()
{
    const std::vector<std::pair<std::string, Plan>> injections{
        {"first_layer_finalize", Plan{Failure::Finalize, 0, 0, 0, true}},
        {"interior_layer_finalize", Plan{Failure::Finalize, 8, 0, 0, true}},
        {"last_layer_finalize", Plan{Failure::Finalize, 16, 0, 0, true}},
        {"first_layer_diagnostic", Plan{Failure::Diagnose, 0, 0, 0, true}},
        {"interior_layer_diagnostic", Plan{Failure::Diagnose, 5, 0, 0, true}},
        {"final_layer_diagnostic", Plan{Failure::Diagnose, 16, 0, 0, true}}};

    std::vector<Row> failure_rows;
    std::vector<Row> commit_rows;
    int failures = 0;

    for (const auto& [name, r_plan] : injections) {
        Driver subject(true);
        const std::string before = Establish(subject);
        const SectionState baseline = subject.Committed();
        const std::string baseline_snapshot = Snapshot(baseline);

        Injection() = r_plan;
        std::string message = "no exception";
        bool injected = false;
        try {
            subject.Commit(Rejected);
        } catch (const std::exception& r_error) {
            message = r_error.what();
            injected = true;
        }
        Injection() = Plan{};

        const SectionState r_after = subject.Committed();
        const std::string after = Snapshot(r_after);
        const bool preserved = after == baseline_snapshot;
        const double difference = Difference(r_after, baseline);
        const bool increments_preserved = r_after.increments == baseline.increments;

        // Discriminating continuation against an untouched control section.
        subject.Commit(Next);
        subject.Commit(Final);
        const std::string subject_final = Snapshot(subject.Committed());

        Driver control(true);
        const std::string control_start = Establish(control);
        control.Commit(Next);
        control.Commit(Final);
        const double continuation = Difference(subject.Committed(), control.Committed());

        const bool baseline_matches_control = before == control_start;
        const bool ok = injected && preserved && increments_preserved &&
                        baseline_matches_control && continuation == 0.0 &&
                        message.find("task07bb verification-only failure") != std::string::npos;
        if (!ok) {
            ++failures;
        }

        Row row;
        row.fields = {{"case", name},
                      {"phase", r_plan.mode == Failure::Finalize ? "candidate layer finalization"
                                                                 : "candidate committed diagnostic"},
                      {"injected_layer", std::to_string(r_plan.target)},
                      {"layer_count", std::to_string(Points)},
                      {"injected", injected ? "yes" : "no"},
                      {"message", Sanitize(message)},
                      {"snapshot_identical", preserved ? "yes" : "no"},
                      {"committed_increments", std::to_string(r_after.increments)},
                      {"increments_preserved", increments_preserved ? "yes" : "no"},
                      {"max_state_difference", Format(difference)},
                      {"baseline_matches_control", baseline_matches_control ? "yes" : "no"},
                      {"continuation_difference", Format(continuation)},
                      {"status", ok ? "PASS" : "FAIL"}};
        failure_rows.push_back(row);

        Row commit;
        commit.fields = {{"case", name},
                         {"accepted_increments_before", std::to_string(baseline.increments)},
                         {"accepted_increments_after", std::to_string(r_after.increments)},
                         {"committed_layer_count", std::to_string(r_after.layers.size())},
                         {"committed_strain_preserved",
                          r_after.strain == baseline.strain ? "yes" : "no"},
                         {"committed_resultant_preserved",
                          r_after.resultant == baseline.resultant ? "yes" : "no"},
                         {"committed_diagnostics_preserved",
                          r_after.elastic_energy == baseline.elastic_energy &&
                                  r_after.plastic_dissipation == baseline.plastic_dissipation &&
                                  r_after.thickness_strain_mean == baseline.thickness_strain_mean
                              ? "yes" : "no"},
                         {"partial_commit", preserved ? "no" : "yes"},
                         {"status", ok ? "PASS" : "FAIL"}};
        commit_rows.push_back(commit);
    }

    const std::string out = std::string(std::getenv("TASK07BB_OUT"));
    Write(out + "/atomic_failure_injection_checks.csv",
          {"case", "phase", "injected_layer", "layer_count", "injected", "message",
           "snapshot_identical", "committed_increments", "increments_preserved",
           "max_state_difference", "baseline_matches_control", "continuation_difference",
           "status"},
          failure_rows);
    Write(out + "/atomic_commit_checks.csv",
          {"case", "accepted_increments_before", "accepted_increments_after",
           "committed_layer_count", "committed_strain_preserved",
           "committed_resultant_preserved", "committed_diagnostics_preserved",
           "partial_commit", "status"},
          commit_rows);
    return failures;
}

int Contracts()
{
    Driver driver(true);
    driver.Commit(A1);
    driver.Commit(A2);
    std::vector<Row> rows;
    int failures = 0;

    const auto record = [&rows, &failures](const std::string& rCase, long observed,
                                           long expected, double difference,
                                           const std::string& rStatus) {
        const bool ok = observed == expected && difference == 0.0;
        if (!ok) {
            ++failures;
        }
        Row row;
        row.fields = {{"case", rCase},
                      {"inner_integrations", std::to_string(observed)},
                      {"expected_inner_integrations", std::to_string(expected)},
                      {"buffer_difference", Format(difference)},
                      {"status", ok ? "PASS" : rStatus}};
        rows.push_back(row);
    };

    const auto poison_stress = [&driver]() {
        for (std::size_t i = 0; i < 8; ++i) {
            driver.Stress()[i] = StressPoison;
        }
    };
    const auto poison_tangent = [&driver]() {
        for (std::size_t i = 0; i < 8; ++i) {
            for (std::size_t j = 0; j < 8; ++j) {
                driver.Tangent()(i, j) = TangentPoison;
            }
        }
    };
    const auto stress_difference = [&driver]() {
        double difference = 0.0;
        for (std::size_t i = 0; i < 8; ++i) {
            difference = std::max(difference, std::abs(driver.Stress()[i] - StressPoison));
        }
        return difference; // zero when the buffer was left untouched
    };
    const auto tangent_difference = [&driver]() {
        double difference = 0.0;
        for (std::size_t i = 0; i < 8; ++i) {
            for (std::size_t j = 0; j < 8; ++j) {
                difference = std::max(difference,
                                      std::abs(driver.Tangent()(i, j) - TangentPoison));
            }
        }
        return difference;
    };

    Integrations() = 0;
    driver.Respond(Next, true, true);
    record("combined_resultant_and_tangent", Integrations(), static_cast<long>(Points), 0.0,
           "FAIL");

    Integrations() = 0;
    driver.Respond(Next, true, false);
    record("resultant_only", Integrations(), static_cast<long>(Points), 0.0, "FAIL");

    Integrations() = 0;
    driver.Respond(Next, false, true);
    record("tangent_only", Integrations(), static_cast<long>(Points), 0.0, "FAIL");

    Integrations() = 0;
    driver.Respond(Next, false, false);
    record("neither_output", Integrations(), 0, 0.0, "FAIL");

    Integrations() = 0;
    poison_stress();
    driver.Respond(Next, false, true);
    record("tangent_only_preserves_stress", Integrations(), static_cast<long>(Points),
           stress_difference(), "FAIL");

    Integrations() = 0;
    poison_tangent();
    driver.Respond(Next, true, false);
    record("resultant_only_preserves_tangent", Integrations(), static_cast<long>(Points),
           tangent_difference(), "FAIL");

    Integrations() = 0;
    poison_stress();
    poison_tangent();
    driver.Respond(Next, false, false);
    record("no_output_preserves_buffers", Integrations(), 0,
           std::max(stress_difference(), tangent_difference()), "FAIL");

    // The caller's flags and strain buffer must survive an actual response.
    const Target target = Next;
    driver.SetTarget(target);
    driver.SetOptions(true, true);
    driver.Respond(target, true, true);
    double strain_difference = 0.0;
    for (std::size_t i = 0; i < 8; ++i) {
        strain_difference = std::max(strain_difference, std::abs(driver.Strain()[i] - target[i]));
    }
    Row row;
    row.fields = {{"case", "caller_strain_preserved"},
                  {"inner_integrations", "n/a"},
                  {"expected_inner_integrations", "n/a"},
                  {"buffer_difference", Format(strain_difference)},
                  {"status", strain_difference == 0.0 ? "PASS" : "FAIL"}};
    if (strain_difference != 0.0) {
        ++failures;
    }
    rows.push_back(row);

    const std::string out = std::string(std::getenv("TASK07BB_OUT"));
    Write(out + "/native_call_counts.csv",
          {"case", "inner_integrations", "expected_inner_integrations", "buffer_difference",
           "status"},
          rows);
    return failures;
}

double Measure(const std::function<void()>& rWork, int Iterations)
{
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    for (int i = 0; i < Iterations; ++i) {
        rWork();
    }
    const auto stop = Clock::now();
    return std::chrono::duration<double, std::nano>(stop - start).count() / Iterations;
}

int Timing()
{
    const std::string out = std::string(std::getenv("TASK07BB_OUT"));
    const int iterations = std::getenv("TASK07BB_ITERATIONS")
        ? std::atoi(std::getenv("TASK07BB_ITERATIONS")) : 2000;
    const int run = std::getenv("TASK07BB_RUN") ? std::atoi(std::getenv("TASK07BB_RUN")) : 0;
    const std::vector<std::size_t> counts{5, 9, 17, 33};
    std::vector<Row> rows;
    const auto record = [&rows, run](const std::string& rLaw, std::size_t Count,
                                     const std::string& rOperation, double Nanoseconds) {
        Row row;
        row.fields = {{"law", rLaw},
                      {"thickness_points", std::to_string(Count)},
                      {"operation", rOperation},
                      {"run", std::to_string(run)},
                      {"ns_per_call", Format(Nanoseconds)}};
        rows.push_back(row);
    };
    const std::vector<std::pair<std::string, bool>> laws{{"native", false}, {"legacy", true}};
    for (const auto& [label, r_legacy] : laws) {
        for (const std::size_t count : counts) {
            Driver driver(false, count, r_legacy);
            const std::vector<std::pair<std::string, std::function<void()>>> operations{
                {"resultant_only", [&driver]() { driver.Respond(Next, true, false); }},
                {"tangent_only", [&driver]() { driver.Respond(Next, false, true); }},
                {"combined", [&driver]() { driver.Respond(Next, true, true); }},
                {"finalize", [&driver]() { driver.Commit(Next); }},
                {"accepted_update",
                 [&driver]() {
                     driver.Respond(Final, true, true);
                     driver.Commit(Final);
                 }},
            };
            for (const auto& r_operation : operations) {
                for (int i = 0; i < 20; ++i) {
                    r_operation.second();
                }
            }
            const std::size_t rotation = static_cast<std::size_t>(run) % operations.size();
            for (std::size_t i = 0; i < operations.size(); ++i) {
                const auto& r_operation = operations[(i + rotation) % operations.size()];
                record(label, count, r_operation.first,
                       Measure(r_operation.second, iterations));
            }
        }
    }
    Write(out + "/native_timing_raw_run" + std::to_string(run) + ".csv",
          {"law", "thickness_points", "operation", "run", "ns_per_call"}, rows);
    std::cout << "timing run " << run << " completed" << std::endl;
    return 0;
}

} // namespace
} // namespace Kratos

int main(int argc, char** argv)
{
    using namespace Kratos;
    try {
        Kernel kernel;
        auto structural = make_shared<KratosStructuralMechanicsApplication>();
        auto constitutive = make_shared<KratosConstitutiveLawsApplication>();
        auto shell = make_shared<KratosShellConstitutiveLawsApplication>();
        kernel.ImportApplication(structural);
        kernel.ImportApplication(constitutive);
        kernel.ImportApplication(shell);
        if (argc == 3 && std::string(argv[1]) == "timing") {
            setenv("TASK07BB_OUT", argv[2], 1);
            return Kratos::Timing();
        }
        if (argc != 2) {
            std::cerr << "usage: task07bb_atomic_probe OUT_DIRECTORY | timing OUT_DIRECTORY\n";
            return 1;
        }
        setenv("TASK07BB_OUT", argv[1], 1);
        int failures = Kratos::Atomic();
        failures += Kratos::Contracts();
        std::cout << (failures == 0 ? "PASS" : "FAIL") << " " << failures << " failing checks\n";
        return failures == 0 ? 0 : 1;
    } catch (const std::exception& r_error) {
        std::cerr << r_error.what() << '\n';
    }
    return 1;
}
