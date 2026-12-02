// Native material-point contracts and Task 05b-style operation timings.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "geometries/triangle_3d_3.h"
#include "includes/kernel.h"
#include "includes/stream_serializer.h"
#include "constitutive_laws_application.h"
#include "constitutive_laws_application_variables.h"
#include "shell_constitutive_laws_application.h"
#include "structural_mechanics_application.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{
namespace
{
using Law = ConstitutiveLaw;
using Target = std::array<double, 5>;
constexpr auto Name = "PlaneStressJ2Projected5DLaw";
constexpr auto Baseline = "PlaneStressJ2ProjectedLaw";
constexpr double E = 210000.0;
constexpr double Nu = 0.3;
constexpr double Fy = 235.0;
constexpr double StressPoison = -777.0;
constexpr double TangentPoison = -999.0;
constexpr Target A{0.003, 0.0007, 0.0011, 0.0023, -0.0012};
constexpr Target B{-0.003, 0.0002, -0.0021, 0.0018, 0.0013};
constexpr Target C{0.0021, 0.0012, 0.0008, -0.0017, 0.0031};
constexpr std::array Measures{
    Law::StressMeasure_Cauchy, Law::StressMeasure_PK1,
    Law::StressMeasure_PK2, Law::StressMeasure_Kirchhoff};

struct Point
{
    Law::Pointer law;
    Triangle3D3<Node> geometry;
    Properties properties{1};
    ProcessInfo info;
    Vector shape = Vector(3, 1.0 / 3.0);
    Vector strain;
    Vector stress;
    Matrix tangent;
    Matrix F = IdentityMatrix(3);
    Law::Parameters parameters;

    explicit Point(const std::string& rName)
        : law(KratosComponents<Law>::Get(rName).Clone()),
          geometry(make_intrusive<Node>(1, 0.0, 0.0, 0.0),
                   make_intrusive<Node>(2, 1.0, 0.0, 0.0),
                   make_intrusive<Node>(3, 0.0, 1.0, 0.0)),
          strain(law->GetStrainSize(), 0.0),
          stress(law->GetStrainSize(), StressPoison),
          tangent(law->GetStrainSize(), law->GetStrainSize(), TangentPoison),
          parameters(geometry, properties, info)
    {
        properties.SetValue(YOUNG_MODULUS, E);
        properties.SetValue(POISSON_RATIO, Nu);
        properties.SetValue(YIELD_STRESS, Fy);
        info.SetValue(DOMAIN_SIZE, 3);
        info.SetValue(STEP, 2);
        info.SetValue(NL_ITERATION_NUMBER, 1);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(tangent);
        parameters.SetShapeFunctionsValues(shape);
        parameters.SetDeformationGradientF(F);
        parameters.SetDeterminantF(1.0);
        SetFlags(true, true);
        Reset();
    }

    void Reset()
    {
        law->InitializeMaterial(properties, geometry, shape);
    }

    void SetFlags(bool Stress, bool Tangent, bool PrescribedStrain = true)
    {
        auto& r_flags = parameters.GetOptions();
        r_flags.Set(Law::USE_ELEMENT_PROVIDED_STRAIN, PrescribedStrain);
        r_flags.Set(Law::COMPUTE_STRESS, Stress);
        r_flags.Set(Law::COMPUTE_CONSTITUTIVE_TENSOR, Tangent);
    }

    void SetTarget(const Target& rTarget)
    {
        std::copy_n(rTarget.begin(), strain.size(), strain.begin());
    }

    void Poison()
    {
        std::fill(stress.begin(), stress.end(), StressPoison);
        for (std::size_t i = 0; i < tangent.size1(); ++i) {
            for (std::size_t j = 0; j < tangent.size2(); ++j) {
                tangent(i,j) = TangentPoison;
            }
        }
    }

    void Trial(Law::StressMeasure Measure = Law::StressMeasure_PK2)
    {
        law->CalculateMaterialResponse(parameters, Measure);
    }

    void Finalize(Law::StressMeasure Measure = Law::StressMeasure_PK2)
    {
        law->FinalizeMaterialResponse(parameters, Measure);
    }
};

struct Evidence
{
    std::ofstream output;
    int failures = 0;

    explicit Evidence(const std::string& rName) : output(rName)
    {
        output.exceptions(std::ios::failbit | std::ios::badbit);
        output << std::unitbuf << "case,status\n";
    }

    void Check(const std::string& rCase, bool Pass)
    {
        output << rCase << ',' << (Pass ? "PASS" : "FAIL") << '\n';
        failures += !Pass;
    }

    template<class TFunction>
    void Reject(const std::string& rCase, const std::string& rExpected, TFunction Function)
    {
        try {
            Function();
        } catch (const Exception& rError) {
            Check(rCase, std::string(rError.what()).find(rExpected) != std::string::npos);
            return;
        }
        Check(rCase, false);
    }
};

double Alpha(Law& rLaw)
{
    double value = -1.0;
    return rLaw.GetValue(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN, value);
}

bool SameState(Law& rLeft, Law& rRight)
{
    Matrix left_tensor, right_tensor;
    Vector left_stress, right_stress;
    double left_dissipation, right_dissipation;
    rLeft.GetValue(PLASTIC_STRAIN_TENSOR, left_tensor);
    rRight.GetValue(PLASTIC_STRAIN_TENSOR, right_tensor);
    rLeft.GetValue(CAUCHY_STRESS_VECTOR, left_stress);
    rRight.GetValue(CAUCHY_STRESS_VECTOR, right_stress);
    rLeft.GetValue(PLASTIC_DISSIPATION, left_dissipation);
    rRight.GetValue(PLASTIC_DISSIPATION, right_dissipation);
    return norm_frobenius(left_tensor - right_tensor) == 0.0 &&
        norm_2(left_stress - right_stress) == 0.0 &&
        Alpha(rLeft) == Alpha(rRight) && left_dissipation == right_dissipation;
}

int Contracts(const std::string& rOut)
{
    Evidence response(rOut + "/response_contract_checks.csv");
    Evidence history(rOut + "/native_history_contracts.csv");
    Evidence invalid(rOut + "/invalid_input_checks.csv");
    Point point(Name);
    auto virgin = point.law->Clone();
    Law::Features features;
    point.law->GetLawFeatures(features);
    response.Check("features", features.mStrainSize == 5 && features.mSpaceDimension == 3 &&
        features.mOptions.Is(Law::PLANE_STRESS_LAW) && features.mOptions.Is(Law::INFINITESIMAL_STRAINS) &&
        features.mOptions.Is(Law::ISOTROPIC) && features.mOptions.IsNot(Law::THREE_DIMENSIONAL_LAW) &&
        features.mOptions.IsNot(Law::FINITE_STRAINS) && features.mStrainMeasures.size() == 1 &&
        features.mStrainMeasures.front() == Law::StrainMeasure_Infinitesimal &&
        point.law->GetStressMeasure() == Law::StressMeasure_Cauchy);
    response.Check("lifecycle_flags", point.law->RequiresFinalizeMaterialResponse() &&
        !point.law->RequiresInitializeMaterialResponse());
    point.SetTarget(A);
    point.Trial();
    const Vector stress = point.stress;
    const Vector input = point.strain;
    const Matrix tangent = point.tangent;
    const Vector untouched(5, StressPoison);
    const Matrix untouched_matrix(5, 5, TangentPoison);
    for (const auto measure : Measures) {
        const auto label = std::to_string(static_cast<int>(measure));
        for (unsigned mode = 0; mode < 4; ++mode) {
            const bool need_stress = mode & 1;
            const bool need_tangent = mode & 2;
            point.Poison();
            point.SetFlags(need_stress, need_tangent);
            point.Trial(measure);
            response.Check("measure_" + label + "_mode_" + std::to_string(mode),
                norm_2(point.stress - (need_stress ? stress : untouched)) == 0.0 &&
                norm_frobenius(point.tangent - (need_tangent ? tangent : untouched_matrix)) == 0.0 &&
                norm_2(point.strain - input) == 0.0 && SameState(*point.law, *virgin));
        }
        Point comparison(Name);
        point.Reset();
        point.SetTarget(A);
        point.Finalize(measure);
        comparison.SetTarget(A);
        comparison.Finalize();
        history.Check("initial_finalize_measure_" + label, SameState(*point.law, *comparison.law));
        point.Reset();
    }
    point.stress.resize(3, false);
    point.tangent.resize(2, 4, false);
    point.SetTarget(A);
    point.SetFlags(true, true);
    point.Trial();
    response.Check("requested_buffers_resize_to_five", point.stress.size() == 5 &&
        point.tangent.size1() == 5 && point.tangent.size2() == 5 &&
        norm_2(point.stress - stress) == 0.0 && norm_frobenius(point.tangent - tangent) == 0.0);
    point.SetFlags(true, true);
    point.SetTarget(B);
    point.Trial();
    point.SetTarget(A);
    point.Trial();
    history.Check("trial_A_after_B_exact", norm_2(point.stress - stress) == 0.0 &&
        norm_frobenius(point.tangent - tangent) == 0.0);
    point.Trial();
    history.Check("repeated_trial_A_exact", norm_2(point.stress - stress) == 0.0 &&
        norm_frobenius(point.tangent - tangent) == 0.0 && SameState(*point.law, *virgin));
    double a_trial = -1.0;
    point.law->CalculateValue(point.parameters, EQUIVALENT_PLASTIC_STRAIN, a_trial);
    Vector eps_p, committed_eps_p, trial_stress;
    Matrix trial_tensor;
    point.law->CalculateValue(point.parameters, PLASTIC_STRAIN_VECTOR, eps_p);
    point.law->CalculateValue(point.parameters, PLASTIC_STRAIN_TENSOR, trial_tensor);
    point.law->CalculateValue(point.parameters, CAUCHY_STRESS_VECTOR, trial_stress);
    point.law->GetValue(PLASTIC_STRAIN_VECTOR, committed_eps_p);
    history.Check("trial_and_committed_observables", point.law->Has(PLASTIC_STRAIN_TENSOR) &&
        point.law->Has(ACCUMULATED_PLASTIC_STRAIN) && !point.law->Has(STRAIN_ENERGY) &&
        a_trial > 0.0 && Alpha(*point.law) == 0.0 && norm_2(committed_eps_p) == 0.0 &&
        norm_2(trial_stress - stress) == 0.0 && eps_p.size() == 5 &&
        eps_p[2] == 2.0 * trial_tensor(0,1) && eps_p[3] == 2.0 * trial_tensor(1,2) &&
        eps_p[4] == 2.0 * trial_tensor(0,2) && trial_tensor(2,2) != 0.0);
    point.SetTarget(C);
    point.Poison();
    point.Finalize();
    Point direct(Name);
    direct.SetTarget(C);
    direct.Finalize();
    history.Check("commit_new_target_after_rejected_trials", SameState(*point.law, *direct.law) &&
        norm_2(point.stress - untouched) == 0.0 &&
        norm_frobenius(point.tangent - untouched_matrix) == 0.0);
    auto clone = point.law->Clone();
    history.Check("clone_state", SameState(*point.law, *clone));
    point.SetTarget(B);
    clone->FinalizeMaterialResponseCauchy(point.parameters);
    history.Check("clone_independence_and_shared_properties", SameState(*point.law, *direct.law) &&
        !SameState(*point.law, *clone));
    auto independent = virgin->Clone();
    independent->InitializeMaterial(point.properties, point.geometry, point.shape);
    history.Check("new_instance_shared_properties", SameState(*independent, *virgin) &&
        SameState(*point.law, *direct.law));

    StreamSerializer serializer;
    serializer.save("MaterialPoint", clone);
    StreamSerializer reader(serializer.GetStringRepresentation());
    Law::Pointer restored;
    reader.load("MaterialPoint", restored);
    history.Check("serializer_polymorphic_full_history", restored->Info() == Name && SameState(*clone, *restored));
    point.SetTarget(A);
    clone->CalculateMaterialResponseCauchy(point.parameters);
    const Vector ref_stress = point.stress;
    const Matrix ref_tangent = point.tangent;
    restored->CalculateMaterialResponseCauchy(point.parameters);
    history.Check("serializer_continuation", norm_2(ref_stress - point.stress) == 0.0 &&
        norm_frobenius(ref_tangent - point.tangent) == 0.0);
    point.Reset();
    history.Check("material_reinitialization", SameState(*point.law, *virgin));

    auto check_material = [&](const std::string& rCase, const Variable<double>& rVariable,
                              double Bad, double Good, const std::string& rExpected) {
        point.properties.SetValue(rVariable, Bad);
        invalid.Reject(rCase, rExpected, [&] {
            point.law->Check(point.properties, point.geometry, point.info);
        });
        point.properties.SetValue(rVariable, Good);
    };
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    check_material("E_zero", YOUNG_MODULUS, 0.0, E, "YOUNG_MODULUS");
    check_material("E_negative", YOUNG_MODULUS, -E, E, "YOUNG_MODULUS");
    check_material("E_infinite", YOUNG_MODULUS, inf, E, "YOUNG_MODULUS");
    check_material("fy_negative", YIELD_STRESS, -Fy, Fy, "YIELD_STRESS");
    check_material("fy_zero", YIELD_STRESS, 0.0, Fy, "YIELD_STRESS");
    check_material("fy_nan", YIELD_STRESS, nan, Fy, "YIELD_STRESS");
    check_material("nu_half", POISSON_RATIO, 0.5, Nu, "POISSON_RATIO");
    check_material("nu_above_half", POISSON_RATIO, 0.51, Nu, "POISSON_RATIO");
    check_material("nu_minus_one", POISSON_RATIO, -1.0, Nu, "POISSON_RATIO");
    check_material("nu_below_minus_one", POISSON_RATIO, -1.1, Nu, "POISSON_RATIO");
    check_material("nu_nan", POISSON_RATIO, nan, Nu, "POISSON_RATIO");
    check_material("application_hardening", SHELL_CL_ISOTROPIC_HARDENING_MODULUS,
        1.0, 0.0, "SHELL_CL_ISOTROPIC_HARDENING_MODULUS");
    check_material("core_hardening", ISOTROPIC_HARDENING_MODULUS, 1.0, 0.0, "ISOTROPIC_HARDENING_MODULUS");
    check_material("kinematic_hardening", KINEMATIC_HARDENING_MODULUS, 1.0, 0.0, "KINEMATIC_HARDENING_MODULUS");
    point.properties.SetValue(HARDENING_CURVE, 1);
    invalid.Reject("requested_hardening_curve", "perfect plasticity", [&] { point.Trial(); });
    point.properties.SetValue(HARDENING_CURVE, 3);
    for (auto size : {3, 6}) {
        point.strain.resize(size, false);
        invalid.Reject("strain_size_" + std::to_string(size), "five finite strain", [&] { point.Trial(); });
    }
    point.strain.resize(5, false);
    point.SetTarget(A);
    point.strain[4] = inf;
    invalid.Reject("nonfinite_strain_infinity", "five finite strain", [&] { point.Trial(); });
    point.strain[4] = nan;
    invalid.Reject("nonfinite_strain_nan_finalization", "five finite strain", [&] { point.Finalize(); });
    history.Check("failed_finalize_preserves_commit", SameState(*point.law, *virgin));
    point.SetTarget(A);
    point.SetFlags(true, true, false);
    invalid.Reject("requires_prescribed_strain", "element-provided", [&] { point.Trial(); });
    point.SetFlags(true, true);
    for (auto initial_size : {3, 5, 6}) {
        auto initial = make_intrusive<InitialState>(3);
        initial->SetInitialStressVector(Vector(initial_size, 10.0));
        initial->SetInitialStrainVector(Vector(initial_size, 0.0001));
        point.law->SetInitialState(initial);
        invalid.Reject("initial_state_" + std::to_string(initial_size), "external InitialState", [&] { point.Trial(); });
    }
    point.law->SetInitialState(nullptr);
    response.Check("valid_after_input_rejections", [&] {
        point.Trial();
        return norm_2(point.stress - stress) == 0.0;
    }());
    return response.failures + history.failures + invalid.failures;
}

struct Workloads
{
    std::array<Target, 96> elastic{};
    std::array<Target, 96> plastic{};
    std::array<Target, 96> history{};

    explicit Workloads(bool Transverse)
    {
        for (std::size_t i = 0; i < elastic.size(); ++i) {
            const double t = static_cast<double>(i) / 95.0;
            elastic[i] = {0.0001 * t, -0.00004, 0.00006 * (1.0 - t),
                Transverse ? 0.00012 * t : 0.0, Transverse ? -0.00008 * t : 0.0};
            plastic[i] = {0.003 + 0.001 * t, 0.0008 - 0.001 * t, 0.0012 * (1.0 - t),
                Transverse ? 0.0017 * (1.0 - t) : 0.0, Transverse ? -0.002 * t : 0.0};
            const int cycle = (i / 12) % 4;
            const double p = static_cast<double>(i % 12) / 11.0;
            const std::array<double, 4> ramp{p, 1.0 - p, -p, p - 1.0};
            history[i] = {0.0035 * ramp[cycle], 0.0012 * ramp[(cycle + 1) % 4], 0.0021 * ramp[(cycle + 2) % 4],
                Transverse ? 0.0016 * ramp[(cycle + 3) % 4] : 0.0, Transverse ? 0.003 * ramp[cycle] : 0.0};
        }
    }
};

void Benchmark(const std::string& rOutput, int RunNumber)
{
    std::ofstream out(rOutput);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << "process,repetition,law,workload,operation,calls,ns_per_call,checksum\n";
    out << std::setprecision(17);
    const std::array cases{"projected_3c_subspace", "projected_5c_subspace", "projected_5c_mixed"};
    const std::array operations{"stress", "tangent", "combined", "finalize", "accepted_history"};
    for (int rep = -1; rep < 7; ++rep) {
        for (int schedule = 0; schedule < 3; ++schedule) {
            const int mode = (schedule + rep + RunNumber + 6) % 3;
            Point point(mode == 0 ? Baseline : Name);
            const Workloads input(mode == 2);
            for (int active : {0, 1}) {
                const auto& targets = active ? input.plastic : input.elastic;
                for (const auto& target : targets) {
                    point.SetTarget(target);
                    double alpha = -1.0;
                    point.law->CalculateValue(point.parameters, SHELL_CL_EQUIVALENT_PLASTIC_STRAIN, alpha);
                    KRATOS_ERROR_IF((alpha > 0.0) != static_cast<bool>(active)) << "Unexpected benchmark branch.";
                }
                for (int op = 0; op < 5; ++op) {
                    const int phase = (op + rep + RunNumber + 6) % 5;
                    if (phase == 4 && active == 0) {
                        continue;
                    }
                    const bool stress = phase == 0 || phase == 2 || phase == 4;
                    const bool tangent = phase == 1 || phase == 2 || phase == 4;
                    const auto& pool = phase == 4 ? input.history : targets;
                    const int batches = phase == 3 ? 1500 : 240;
                    point.SetFlags(stress, tangent);
                    double seconds = 0.0;
                    double checksum = 0.0;
                    if (phase == 3) {
                        // Prepare each virgin finalization instance outside its measured batch.
                        std::vector<Law::Pointer> laws;
                        laws.reserve(batches);
                        for (int i = 0; i < batches; ++i) {
                            laws.push_back(point.law->Clone());
                            laws.back()->InitializeMaterial(point.properties, point.geometry, point.shape);
                        }
                        point.Poison();
                        const auto start = std::chrono::steady_clock::now();
                        for (int i = 0; i < batches; ++i) {
                            point.SetTarget(pool[i % pool.size()]);
                            laws[i]->FinalizeMaterialResponsePK2(point.parameters);
                        }
                        seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                        for (const auto& law : laws) {
                            checksum += Alpha(*law);
                        }
                        KRATOS_ERROR_IF(point.stress[0] != StressPoison || point.tangent(0,0) != TangentPoison)
                            << "Finalization touched output.";
                    } else {
                        const auto start = std::chrono::steady_clock::now();
                        for (int batch = 0; batch < batches; ++batch) {
                            if (phase == 4) {
                                point.Reset();
                            }
                            for (const auto& target : pool) {
                                point.SetTarget(target);
                                point.Poison();
                                point.Trial();
                                if (stress) {
                                    checksum += point.stress[0] + point.stress[point.stress.size() - 1];
                                }
                                if (tangent) {
                                    checksum += point.tangent(0,0) + point.tangent(1,1);
                                }
                                if (phase == 4) {
                                    point.Finalize();
                                }
                            }
                        }
                        seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                        KRATOS_ERROR_IF((!stress && point.stress[0] != StressPoison) ||
                            (!tangent && point.tangent(0,0) != TangentPoison)) << "Unrequested output was touched.";
                        point.Reset();
                    }
                    const std::size_t calls = phase == 3 ? batches : batches * pool.size();
                    KRATOS_ERROR_IF_NOT(std::isfinite(checksum) && seconds > 0.0) << "Invalid benchmark measurement.";
                    if (rep >= 0) {
                        out << RunNumber << ',' << rep << ',' << cases[mode] << ','
                            << (phase == 4 ? "history" : active ? "plastic" : "elastic") << ',' << operations[phase]
                            << ',' << calls << ',' << 1.0e9 * seconds / calls << ',' << checksum << '\n';
                    }
                }
            }
        }
    }
}
}
}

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
        if (argc == 3 && std::string(argv[1]) == "contracts") {
            return Contracts(argv[2]) != 0;
        }
        if (argc == 4 && std::string(argv[1]) == "timing") {
            Benchmark(argv[2], std::stoi(argv[3]));
            return 0;
        }
        std::cerr << "usage: task07a_native_probe contracts OUT | timing CSV RUN\n";
    } catch (const std::exception& rError) {
        std::cerr << rError.what() << '\n';
    }
    return 1;
}
