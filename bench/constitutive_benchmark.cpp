// Task 05b — native constitutive benchmark for the three-component plane-stress
// J2 laws (S235, H = 0) on the pinned Kratos v10.4.3 Release build
// (96bad120e292818e24589cb5edc5a1237c89c550), with the corrected Task 05b
// benchmark methodology. The same executable source is compiled and run against
// BOTH the unmodified (baseline) and the fused-response (optimized)
// ShellConstitutiveLawsApplication libraries; the patch only adds a virtual
// override in an existing vtable slot, so the class layout and ABI are
// unchanged.
//
// Laws compared in one C++ process, Python interpreter excluded from the timed
// region:
//   stock    : GenericSmallStrainIsotropicPlasticityPlaneStress (default
//              second-order numerical tangent)
//   j2       : PlaneStressJ2ElastoPlasticLaw (constrained 3D, H = 0)
//   projected: PlaneStressJ2ProjectedLaw (analytical tangent; baseline does two
//              Integrate() calls for a combined request, optimized does one)
//
// Corrected methodology vs Task 05 (Section 5 of the task):
//   5.1 Output buffers are explicitly poisoned before every operation. The
//       timed loop consumes ONLY the outputs the operation is contractually
//       required to produce (stress-only reads the stress vector, tangent-only
//       reads the constitutive matrix, combined reads both). Finalization-only
//       operations never read the stress buffer (finalize writes no outputs),
//       so an unchanged buffer is not treated as a calculated result.
//       Committed-state diagnostics are taken outside the timed region.
//       Unrequested output buffers are checked to be untouched (still poison)
//       after the operation.
//   5.2 Committed-state probe per trial operation: (a) a subsequent independent
//       probe response at pool[0] must be bitwise identical to the warm-up probe
//       (valid for every law: the trial response is a pure function of the
//       committed state and the input); (b) committed observables through the
//       public interface — plastic strain vector, equivalent plastic strain,
//       plastic dissipation — are snapshotted before/after. For the projected
//       law these GetValue variables are committed-valued (they read
//       mCommittedPlasticStrainTensor / mEquivalentPlasticStrain /
//       mPlasticDissipation); for the j2 law they read mTrialResult and for the
//       stock law the trial internal state, so they are marked "trial" and are
//       NOT used as committed-state evidence for those laws (limitation
//       recorded in committed_semantics).
//   5.3 Deterministic schedule: within each workload, repetitions rotate BOTH
//       the law order and the operation order (rotate by rep). The same
//       --laws/--ops/--reps arguments reproduce the identical schedule for the
//       baseline and optimized runs.
//   5.4 Workload inputs are the regenerated Task 05 deterministic files
//       (scripts/generate_constitutive_workloads.py, seed 20261205); hashes in
//       results/constitutive_optimization/workload_input_hashes.txt.
//   5.5 Separate timing boundaries, reported as separate ops:
//         stress                  fixed-history, COMPUTE_STRESS only
//         tangent                 fixed-history, COMPUTE_CONSTITUTIVE_TENSOR only
//         combined                fixed-history, both flags
//         finalize                finalization WITHOUT a matching prior trial
//         finalize_repeat         repeated finalization at an already committed target
//         finalize_after_trial    finalization immediately after a matching trial
//         increment_total         complete accepted increment (workload H), one
//                                 full history pass per batch, batch-level clock
//         increment_eval / increment_finalize   per-step split (per-call clocks;
//                                 overhead quantified by the clock op)
//         empty                   harness loop overhead (no law call)
//         clock                   steady_clock call overhead (per-call)
//       Batch-level clocks are used for all primary measurements; per-call
//       clocks are used only for component splits and are flagged clock_mode=per_call.
//
// Usage:
//   constitutive_benchmark --workload-dir DIR [--laws stock,j2,projected]
//       [--ops ...] [--reps 7] [--batches 30] [--out timing.csv] [--verify verify.csv]
//       [--refinement n1,n2,...] [--out-refinement refinement.csv]

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "includes/kernel.h"
#include "includes/constitutive_law.h"
#include "includes/properties.h"
#include "includes/process_info.h"
#include "includes/node.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_3d_3.h"

#include "constitutive_laws_application.h"
#include "structural_mechanics_application.h"
#include "shell_constitutive_laws_application.h"
#include "shell_constitutive_laws_application_variables.h"

#include "custom_constitutive/small_strains/plasticity/generic_small_strain_isotropic_plasticity_plane_stress.h"
#include "custom_constitutive/auxiliary_files/cl_integrators/generic_cl_integrator_plasticity.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/plane_stress_von_mises_yield_surface.h"
#include "custom_constitutive/auxiliary_files/plastic_potentials/plane_stress_von_mises_plastic_potential.h"
#include "custom_constitutive/plane_stress_j2_elastoplastic_law.h"
#include "custom_constitutive/plane_stress_j2_projected_law.h"

namespace Kratos
{

using StockLaw = GenericSmallStrainIsotropicPlasticityPlaneStress<
    GenericConstitutiveLawIntegratorPlasticity<
        PlaneStressVonMisesYieldSurface<PlaneStressVonMisesPlasticPotential<3>>>>;

static constexpr double E = 210000.0, NU = 0.3, FY = 235.0;
// Poison values for output buffers (5.1): an unrequested output must still
// hold the poison after the operation, proving it was not written.
static constexpr double kStressPoison = -777.0;
static constexpr double kTangentPoison = -999.0;

struct Input
{
    double strain[3];
    double q_trial;
    bool plastic;
    double ref_stress[3];
    double ref_con3d[3]; // only for history steps
};

struct Workload
{
    std::string name;
    std::vector<std::array<double, 3>> preload;
    std::vector<Input> trials;   // T rows (fixed-history pool)
    std::vector<Input> history;  // S rows (accepted increments)
};

struct MaterialPoint
{
    ConstitutiveLaw::Pointer law;
    Geometry<Node>::Pointer geom;
    Properties props;
    ProcessInfo info;
    Vector strain, stress;
    Matrix tangent;
    ConstitutiveLaw::Parameters params;

    MaterialPoint(ConstitutiveLaw::Pointer p_law, Geometry<Node>::Pointer p_geom, std::size_t props_id,
          int domain_size)
        : law(std::move(p_law)), geom(std::move(p_geom)), props(props_id),
          strain(3), stress(3), tangent(3, 3, false),
          params(*geom, props, info)
    {
        info.SetValue(DOMAIN_SIZE, domain_size);
        // STEP=2 avoids the stock law's STEP==1 && NL_ITERATION_NUMBER==1
        // elastic-only first-computation branch (see tests/test_upstream_s235.py).
        info.SetValue(STEP, 2);
        info.SetValue(NL_ITERATION_NUMBER, 1);
        props.SetValue(YOUNG_MODULUS, E);
        props.SetValue(POISSON_RATIO, NU);
        props.SetValue(DENSITY, 0.0);
        props.SetValue(THICKNESS, 1.0);
        props.SetValue(YIELD_STRESS, FY);
        if (domain_size == 2) {
            // Stock-law required properties (qualified configuration,
            // tests/test_upstream_s235.py): perfect plasticity, fracture energy.
            props.SetValue(FRACTURE_ENERGY, 1000.0);
            props.SetValue(HARDENING_CURVE, 3); // HardeningCurveType::PerfectPlasticity
        }
        Vector shape(3);
        for (unsigned i = 0; i < 3; ++i) shape[i] = 1.0 / 3.0;
        law->InitializeMaterial(props, *geom, shape);
        if (law->Check(props, *geom, info) != 0) {
            KRATOS_ERROR << "constitutive law Check failed" << std::endl;
        }
        params.SetStrainVector(strain);
        params.SetStressVector(stress);
        params.SetConstitutiveMatrix(tangent);
        params.SetShapeFunctionsValues(shape);
        params.SetOptions(Flags());
        PoisonOutputs();
    }

    void PoisonOutputs()
    {
        for (int i = 0; i < 3; ++i) stress[i] = kStressPoison;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) tangent(i, j) = kTangentPoison;
    }

    void SetStrain(const double s[3])
    {
        for (int i = 0; i < 3; ++i) strain[i] = s[i];
    }

    void SetOptions(bool compute_stress, bool compute_tangent)
    {
        Flags options;
        options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        options.Set(ConstitutiveLaw::COMPUTE_STRESS, compute_stress);
        options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, compute_tangent);
        params.SetOptions(options);
    }

    void Evaluate() { law->CalculateMaterialResponsePK2(params); }
    void Finalize() { law->FinalizeMaterialResponsePK2(params); }
};

// Committed-state observables through the public interface (5.2). For the
// projected law, GetValue(SHELL_CL_*) reads the committed members
// (mCommittedPlasticStrainTensor / mEquivalentPlasticStrain /
// mPlasticDissipation), so committed_semantics=true. For the j2 law these
// variables read mTrialResult and for the stock law the trial internal state,
// so they are trial-state observables and are not used as committed evidence.
struct CommittedSnapshot
{
    bool committed_semantics = false;
    bool has_ep = false;
    double ep = 0.0;
    bool has_psv = false;
    double psv[3] = {0.0, 0.0, 0.0};
    bool has_diss = false;
    double diss = 0.0;
};

static CommittedSnapshot SnapshotCommitted(ConstitutiveLaw& rLaw, bool committed_semantics)
{
    CommittedSnapshot s;
    s.committed_semantics = committed_semantics;
    if (rLaw.Has(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)) {
        s.has_ep = true;
        rLaw.GetValue(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN, s.ep);
    }
    if (rLaw.Has(SHELL_CL_PLASTIC_STRAIN_VECTOR)) {
        s.has_psv = true;
        Vector v(6);
        rLaw.GetValue(SHELL_CL_PLASTIC_STRAIN_VECTOR, v);
        for (int i = 0; i < 3; ++i) s.psv[i] = v[i];
    }
    if (rLaw.Has(SHELL_CL_PLASTIC_DISSIPATION)) {
        s.has_diss = true;
        rLaw.GetValue(SHELL_CL_PLASTIC_DISSIPATION, s.diss);
    }
    return s;
}

static bool SameSnapshot(const CommittedSnapshot& a, const CommittedSnapshot& b)
{
    if (a.has_ep != b.has_ep || a.has_psv != b.has_psv || a.has_diss != b.has_diss) return false;
    if (a.has_ep && a.ep != b.ep) return false;
    if (a.has_psv && (a.psv[0] != b.psv[0] || a.psv[1] != b.psv[1] || a.psv[2] != b.psv[2])) return false;
    if (a.has_diss && a.diss != b.diss) return false;
    return true;
}

// Independent probe response at a fixed input (5.2): captured during warm-up,
// re-evaluated after all timed batches; bitwise equality proves the committed
// state was untouched by the trial evaluations.
struct ProbeResponse
{
    bool has_stress = false;
    double stress[3] = {0.0, 0.0, 0.0};
    bool has_tangent = false;
    double tangent[9] = {0.0};
};

static Geometry<Node>::Pointer MakeTriangle2D()
{
    auto p1 = make_intrusive<Node>(1, 0.0, 0.0, 0.0);
    auto p2 = make_intrusive<Node>(2, 1.0, 0.0, 0.0);
    auto p3 = make_intrusive<Node>(3, 0.0, 1.0, 0.0);
    Triangle2D3<Node>::PointsArrayType points;
    points.push_back(p1);
    points.push_back(p2);
    points.push_back(p3);
    return Geometry<Node>::Pointer(new Triangle2D3<Node>(points));
}

static Geometry<Node>::Pointer MakeTriangle3D()
{
    auto p1 = make_intrusive<Node>(1, 0.0, 0.0, 0.0);
    auto p2 = make_intrusive<Node>(2, 1.0, 0.0, 0.0);
    auto p3 = make_intrusive<Node>(3, 0.0, 1.0, 0.0);
    Triangle3D3<Node>::PointsArrayType points;
    points.push_back(p1);
    points.push_back(p2);
    points.push_back(p3);
    return Geometry<Node>::Pointer(new Triangle3D3<Node>(points));
}

static ConstitutiveLaw::Pointer MakeLaw(const std::string& name)
{
    if (name == "stock") return ConstitutiveLaw::Pointer(new StockLaw());
    if (name == "j2") return ConstitutiveLaw::Pointer(new PlaneStressJ2ElastoPlasticLaw());
    if (name == "projected") return ConstitutiveLaw::Pointer(new PlaneStressJ2ProjectedLaw());
    KRATOS_ERROR << "unknown law " << name << std::endl;
}

// A fresh, initialized, preloaded point for one law.
// Returns a heap-allocated point: ConstitutiveLaw::Parameters holds raw
// pointers into the MaterialPoint's own vectors, so the point must never be
// moved or copied after construction.
static std::unique_ptr<MaterialPoint> MakePoint(const std::string& law_name, const Workload& wl)
{
    ConstitutiveLaw::Pointer proto = MakeLaw(law_name);
    if (law_name == "stock") {
        auto p = std::make_unique<MaterialPoint>(proto->Clone(), MakeTriangle2D(), 1, 2);
        for (const auto& s : wl.preload) {
            p->SetStrain(s.data());
            p->SetOptions(true, true);
            p->Evaluate();
            p->Finalize();
        }
        return p;
    }
    auto p = std::make_unique<MaterialPoint>(proto->Clone(), MakeTriangle3D(), 1, 3);
    if (law_name == "j2") {
        p->props.SetValue(SHELL_CL_ISOTROPIC_HARDENING_MODULUS, 0.0);
    }
    for (const auto& s : wl.preload) {
        p->SetStrain(s.data());
        p->SetOptions(true, true);
        p->Evaluate();
        p->Finalize();
    }
    return p;
}

static std::vector<std::string> Split(const std::string& s, char sep)
{
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, sep)) out.push_back(item);
    return out;
}

static Workload LoadWorkload(const std::string& path, const std::string& name)
{
    Workload wl;
    wl.name = name;
    std::ifstream in(path);
    if (!in) KRATOS_ERROR << "cannot open " << path << std::endl;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        auto f = Split(line, ',');
        if (f[0] == "P") {
            wl.preload.push_back({std::stod(f[1]), std::stod(f[2]), std::stod(f[3])});
        } else if (f[0] == "T") {
            Input in_;
            in_.strain[0] = std::stod(f[1]); in_.strain[1] = std::stod(f[2]); in_.strain[2] = std::stod(f[3]);
            in_.q_trial = std::stod(f[4]);
            in_.plastic = std::stoi(f[5]) != 0;
            in_.ref_stress[0] = std::stod(f[6]); in_.ref_stress[1] = std::stod(f[7]); in_.ref_stress[2] = std::stod(f[8]);
            if (f.size() >= 12) {
                in_.ref_con3d[0] = std::stod(f[9]); in_.ref_con3d[1] = std::stod(f[10]); in_.ref_con3d[2] = std::stod(f[11]);
            } else {
                in_.ref_con3d[0] = in_.ref_con3d[1] = in_.ref_con3d[2] = 0.0;
            }
            wl.trials.push_back(in_);
        } else if (f[0] == "S") {
            Input in_;
            in_.strain[0] = std::stod(f[1]); in_.strain[1] = std::stod(f[2]); in_.strain[2] = std::stod(f[3]);
            in_.plastic = std::stoi(f[4]) != 0;
            in_.q_trial = 0.0;
            in_.ref_stress[0] = std::stod(f[5]); in_.ref_stress[1] = std::stod(f[6]); in_.ref_stress[2] = std::stod(f[7]);
            if (f.size() >= 10) {
                in_.ref_con3d[0] = std::stod(f[8]); in_.ref_con3d[1] = std::stod(f[9]);
                in_.ref_con3d[2] = std::stod(f[10]);
            } else {
                in_.ref_con3d[0] = in_.ref_con3d[1] = in_.ref_con3d[2] = 0.0;
            }
            wl.history.push_back(in_);
        }
    }
    return wl;
}

static double Now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// Public per-law diagnostics of the constrained 3D law (SHELL_CL_* variables);
// empty fields for laws that do not expose them (marked unavailable, not zero).
static std::string DiagnosticsString(ConstitutiveLaw& rLaw)
{
    auto get_int = [&](const Variable<int>& rVar) -> std::string {
        if (!rLaw.Has(rVar)) return "";
        int v = 0;
        rLaw.GetValue(rVar, v);
        return std::to_string(v);
    };
    return get_int(SHELL_CL_TOTAL_CONSTITUTIVE_CALLS) + "," + get_int(SHELL_CL_TOTAL_ELASTIC_CALLS) + ","
         + get_int(SHELL_CL_TOTAL_PLASTIC_CALLS) + "," + get_int(SHELL_CL_TOTAL_LOCALLY_SUBSTEPPED_CALLS) + ","
         + get_int(SHELL_CL_TOTAL_LOCAL_SUBSTEPS) + "," + get_int(SHELL_CL_MAXIMUM_SUBSTEP_DEPTH) + ","
         + get_int(SHELL_CL_TOTAL_TANGENT_FALLBACK_CALLS);
}

// Committed observables for the untimed verification pass.
static std::string ObservablesString(ConstitutiveLaw& rLaw)
{
    auto get_d = [&](const Variable<double>& rVar) -> std::string {
        if (!rLaw.Has(rVar)) return "";
        double v = 0.0;
        rLaw.GetValue(rVar, v);
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.17g", v);
        return buf;
    };
    std::string psv;
    if (rLaw.Has(SHELL_CL_PLASTIC_STRAIN_VECTOR)) {
        Vector v(6);
        rLaw.GetValue(SHELL_CL_PLASTIC_STRAIN_VECTOR, v);
        char buf[3][64];
        for (int i = 0; i < 3; ++i) std::snprintf(buf[i], sizeof(buf[i]), "%.17g", v[i]);
        psv = std::string(buf[0]) + ";" + buf[1] + ";" + buf[2];
    }
    return get_d(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN) + "," + psv + "," + get_d(SHELL_CL_PLASTIC_DISSIPATION);
}

static void PrintLoadedKratosLibraries()
{
    std::ifstream maps("/proc/self/maps");
    std::string line;
    std::vector<std::string> seen;
    while (std::getline(maps, line)) {
        auto pos = line.find("/home/");
        if (pos == std::string::npos) pos = line.find("/mnt/");
        if (pos == std::string::npos) continue;
        std::string path = line.substr(pos);
        if (path.find("libKratos") == std::string::npos && path.find("Kratos") == std::string::npos) continue;
        path = path.substr(0, path.find(' '));
        if (std::find(seen.begin(), seen.end(), path) == seen.end()) {
            seen.push_back(path);
            std::cerr << "[loaded-lib] " << path << std::endl;
        }
    }
}

} // namespace Kratos

int main(int argc, char** argv)
{
    using namespace Kratos;
    std::string workload_dir, out_path = "-", verify_path = "", refinement_path = "";
    std::vector<std::string> laws = {"stock", "j2", "projected"};
    std::vector<std::string> ops = {"stress", "tangent", "combined", "finalize", "finalize_repeat",
                                     "finalize_after_trial", "increment", "empty", "clock"};
    std::vector<int> refinements;
    int reps = 7, batches = 30;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() { return std::string(argv[++i]); };
        if (a == "--workload-dir") workload_dir = next();
        else if (a == "--out") out_path = next();
        else if (a == "--verify") verify_path = next();
        else if (a == "--out-refinement") refinement_path = next();
        else if (a == "--laws") laws = Split(next(), ',');
        else if (a == "--ops") ops = Split(next(), ',');
        else if (a == "--refinements") { for (auto& s : Split(next(), ',')) refinements.push_back(std::stoi(s)); }
        else if (a == "--reps") reps = std::stoi(next());
        else if (a == "--batches") batches = std::stoi(next());
        else { std::cerr << "unknown arg " << a << std::endl; return 2; }
    }
    if (workload_dir.empty()) { std::cerr << "--workload-dir required" << std::endl; return 2; }

    Kernel kernel;
    kernel.ImportApplication(std::make_shared<KratosConstitutiveLawsApplication>());
    kernel.ImportApplication(std::make_shared<KratosStructuralMechanicsApplication>());
    kernel.ImportApplication(std::make_shared<KratosShellConstitutiveLawsApplication>());
    PrintLoadedKratosLibraries();

    // Workloads: all CSVs in the dir except workloads.json.
    std::vector<Workload> workloads;
    for (auto& entry : std::filesystem::directory_iterator(workload_dir)) {
        if (entry.path().extension() == ".csv") {
            workloads.push_back(LoadWorkload(entry.path().string(), entry.path().stem().string()));
        }
    }
    std::sort(workloads.begin(), workloads.end(), [](const Workload& a, const Workload& b) { return a.name < b.name; });

    std::ofstream out(out_path == "-" ? "/dev/stdout" : out_path);
    out << "law,workload,op,rep,batch,calls,seconds,ns_per_call,checksum,history_unchanged,"
           "probe_identical,untouched_ok,committed_semantics,clock_mode\n";
    out.precision(17);

    auto has_op = [&](const std::string& o) { return std::find(ops.begin(), ops.end(), o) != ops.end(); };
    auto has_law = [&](const std::string& l) { return std::find(laws.begin(), laws.end(), l) != laws.end(); };
    auto emit = [&](const std::string& law_name, const std::string& wl, const std::string& op, int rep, int b,
                    std::size_t calls, double seconds, double checksum, const std::string& hist,
                    const std::string& probe, const std::string& untouched, const std::string& semantics,
                    const std::string& clock_mode) {
        out << law_name << ',' << wl << ',' << op << ',' << rep << ',' << b << ',' << calls << ',' << seconds
            << ',' << (calls ? seconds * 1e9 / calls : 0.0) << ',' << checksum << ',' << hist << ',' << probe
            << ',' << untouched << ',' << semantics << ',' << clock_mode << "\n";
    };

    for (const Workload& wl : workloads) {
        const std::vector<Input>& pool = !wl.trials.empty() ? wl.trials : wl.history;
        for (int rep = 0; rep < reps; ++rep) {
            // 5.3 deterministic schedule: rotate law order and op order by rep.
            std::vector<std::string> rep_laws = laws;
            std::rotate(rep_laws.begin(), rep_laws.begin() + (rep % (int)rep_laws.size()), rep_laws.end());
            std::vector<std::string> rep_ops = ops;
            std::rotate(rep_ops.begin(), rep_ops.begin() + (rep % (int)rep_ops.size()), rep_ops.end());
            for (const std::string& law_name : rep_laws) {
                if (!has_law(law_name)) continue;
                // Committed semantics of the public GetValue observables (5.2):
                // only the projected law exposes committed-valued SHELL_CL_* state.
                const bool committed_semantics = (law_name == "projected");
                const std::string semantics = committed_semantics ? "committed" : "trial";
                for (const std::string& op : rep_ops) {
                    if (!has_op(op)) continue;
                    auto point = MakePoint(law_name, wl); // setup outside the timed region
                    const bool stress_op = op == "stress" || op == "combined";
                    const bool tangent_op = op == "tangent" || op == "combined";
                    double checksum = 0.0;

                    if (op == "empty") {
                        for (int b = 0; b < batches; ++b) {
                            double t0 = Now();
                            for (const Input& in_ : pool) {
                                point->SetStrain(in_.strain);
                                checksum += in_.strain[0] + in_.q_trial;
                            }
                            double t1 = Now();
                            emit(law_name, wl.name, op, rep, b, pool.size(), t1 - t0, checksum, "na", "na", "na", "na", "batch");
                        }
                        continue;
                    }
                    if (op == "clock") {
                        // Quantify the per-call steady_clock overhead used by the
                        // per-call component splits (5.5).
                        for (int b = 0; b < batches; ++b) {
                            double t0 = Now();
                            for (std::size_t k = 0; k < pool.size(); ++k) {
                                checksum += Now();
                            }
                            double t1 = Now();
                            emit(law_name, wl.name, op, rep, b, pool.size(), t1 - t0, checksum, "na", "na", "na", "na", "per_call");
                        }
                        continue;
                    }
                    if (op == "finalize" || op == "finalize_repeat") {
                        // Finalization without a matching prior trial (finalize)
                        // or repeated finalization at an already committed target
                        // (finalize_repeat). 5.1: the timed loop does NOT read the
                        // stress buffer — finalize produces no output buffers; an
                        // unchanged buffer is not a calculated result. Committed
                        // diagnostics are taken outside the timed region.
                        point->SetOptions(true, false);
                        point->PoisonOutputs();
                        point->SetStrain(pool[0].strain);
                        point->Evaluate();   // warm-up trial (untimed)
                        point->Finalize();   // warm-up commit at pool[0] (untimed)
                        double warm_stress[3] = {point->stress[0], point->stress[1], point->stress[2]};
                        const CommittedSnapshot snap0 = SnapshotCommitted(*point->law, committed_semantics);
                        for (int b = 0; b < batches; ++b) {
                            double t0 = Now();
                            for (std::size_t k = 0; k < pool.size(); ++k) {
                                const Input& in_ = op == "finalize" ? pool[k] : pool[0];
                                point->SetStrain(in_.strain);
                                point->Finalize();
                                checksum += in_.strain[0] + in_.strain[1] + in_.strain[2];
                            }
                            double t1 = Now();
                            emit(law_name, wl.name, op, rep, b, pool.size(), t1 - t0, checksum, "na", "na", "na", semantics, "batch");
                        }
                        // Outside the timed region: the stress buffer must be
                        // unchanged (finalize wrote nothing), and repeated
                        // finalization at the committed target must be idempotent
                        // in the committed observables.
                        bool stress_untouched = point->stress[0] == warm_stress[0]
                                             && point->stress[1] == warm_stress[1]
                                             && point->stress[2] == warm_stress[2];
                        const CommittedSnapshot snap1 = SnapshotCommitted(*point->law, committed_semantics);
                        const bool idempotent = SameSnapshot(snap0, snap1);
                        const std::string hist = (op == "finalize_repeat") ? (idempotent ? "1" : "0") : "evolves";
                        emit(law_name, wl.name, op, rep, batches, pool.size(), 0.0, checksum, hist, "na",
                             stress_untouched ? "1" : "0", semantics, "batch");
                        continue;
                    }
                    if (op == "finalize_after_trial") {
                        // Finalization immediately after a matching trial at the
                        // same target (5.5). One batch = one full pass over the
                        // pool with interleaved Evaluate/Finalize on a fresh point
                        // (point creation untimed). The finalize-only time uses
                        // per-call clocks and is flagged clock_mode=per_call.
                        for (int b = 0; b < batches; ++b) {
                            point = MakePoint(law_name, wl);
                            point->SetOptions(true, true);
                            point->PoisonOutputs();
                            double t_fin = 0.0;
                            double t0 = Now();
                            for (std::size_t k = 0; k < pool.size(); ++k) {
                                point->SetStrain(pool[k].strain);
                                point->Evaluate();
                                checksum += point->stress[0] + point->stress[1] + point->stress[2]
                                          + point->tangent(0, 0) + point->tangent(2, 2);
                                double a0 = Now();
                                point->Finalize();
                                double a1 = Now();
                                t_fin += a1 - a0;
                            }
                            double t1 = Now();
                            emit(law_name, wl.name, op, rep, b, pool.size(), t_fin, checksum, "evolves", "na", "na", "na", "per_call");
                            emit(law_name, wl.name, "trial_finalize_pass", rep, b, pool.size(), t1 - t0, checksum, "evolves", "na", "na", "na", "batch");
                        }
                        continue;
                    }
                    if (op == "increment") {
                        if (wl.history.empty()) continue; // accepted-increment op only on workload H
                        // Complete accepted increments (5.5): one batch = one
                        // full history pass on a fresh point, batch-level clock
                        // (primary measurement). The eval/finalize split uses
                        // per-call clocks (flagged) on a separate pass.
                        for (int b = 0; b < batches; ++b) {
                            point = MakePoint(law_name, wl);
                            point->SetOptions(true, true);
                            point->PoisonOutputs();
                            double t0 = Now();
                            for (const Input& in_ : wl.history) {
                                point->SetStrain(in_.strain);
                                point->Evaluate();
                                point->Finalize();
                                checksum += point->stress[0] + point->stress[1] + point->stress[2];
                            }
                            double t1 = Now();
                            emit(law_name, wl.name, "increment_total", rep, b, wl.history.size(), t1 - t0, checksum, "evolves", "na", "na", "na", "batch");

                            point = MakePoint(law_name, wl);
                            point->SetOptions(true, true);
                            point->PoisonOutputs();
                            double t_eval = 0.0, t_fin = 0.0;
                            for (const Input& in_ : wl.history) {
                                point->SetStrain(in_.strain);
                                double a0 = Now();
                                point->Evaluate();
                                double a1 = Now();
                                point->Finalize();
                                double a2 = Now();
                                t_eval += a1 - a0;
                                t_fin += a2 - a1;
                                checksum += point->stress[0] + point->stress[1] + point->stress[2];
                            }
                            emit(law_name, wl.name, "increment_eval", rep, b, wl.history.size(), t_eval, checksum, "evolves", "na", "na", "na", "per_call");
                            emit(law_name, wl.name, "increment_finalize", rep, b, wl.history.size(), t_fin, checksum, "evolves", "na", "na", "na", "per_call");
                        }
                        continue;
                    }
                    // Fixed-history trial evaluation (stress / tangent / combined).
                    // 5.1: poison outputs, consume only requested outputs in the
                    // timed loop. 5.2: committed probe outside the timed region.
                    point->SetOptions(stress_op, tangent_op);
                    point->PoisonOutputs();
                    const CommittedSnapshot snap0 = SnapshotCommitted(*point->law, committed_semantics);
                    // Warm-up batch, untimed.
                    for (std::size_t k = 0; k < pool.size(); ++k) {
                        point->SetStrain(pool[k].strain);
                        point->Evaluate();
                        if (stress_op) checksum += point->stress[0];
                        if (tangent_op) checksum += point->tangent(0, 0);
                    }
                    // Probe response at pool[0], warm-up.
                    point->SetStrain(pool[0].strain);
                    point->Evaluate();
                    ProbeResponse probe;
                    probe.has_stress = stress_op;
                    probe.has_tangent = tangent_op;
                    if (stress_op) for (int i = 0; i < 3; ++i) probe.stress[i] = point->stress[i];
                    if (tangent_op) for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) probe.tangent[3 * i + j] = point->tangent(i, j);
                    for (int b = 0; b < batches; ++b) {
                        double t0 = Now();
                        for (const Input& in_ : pool) {
                            point->SetStrain(in_.strain);
                            point->Evaluate();
                            // Consume only the contractually requested outputs.
                            if (stress_op) checksum += point->stress[0] + point->stress[1] + point->stress[2];
                            if (tangent_op) {
                                for (int i = 0; i < 3; ++i)
                                    for (int j = 0; j < 3; ++j) checksum += point->tangent(i, j);
                            }
                        }
                        double t1 = Now();
                        emit(law_name, wl.name, op, rep, b, pool.size(), t1 - t0, checksum, "na", "na", "na", semantics, "batch");
                    }
                    // Outside the timed region: contract and committed-state probe.
                    bool untouched = true;
                    if (!stress_op) for (int i = 0; i < 3; ++i) untouched = untouched && (point->stress[i] == kStressPoison);
                    if (!tangent_op) for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) untouched = untouched && (point->tangent(i, j) == kTangentPoison);
                    point->SetStrain(pool[0].strain);
                    point->Evaluate();
                    bool probe_ok = true;
                    if (stress_op) for (int i = 0; i < 3; ++i) probe_ok = probe_ok && (point->stress[i] == probe.stress[i]);
                    if (tangent_op) for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) probe_ok = probe_ok && (point->tangent(i, j) == probe.tangent[3 * i + j]);
                    const CommittedSnapshot snap1 = SnapshotCommitted(*point->law, committed_semantics);
                    const bool committed_ok = SameSnapshot(snap0, snap1);
                    const bool unchanged = probe_ok && (!committed_semantics || committed_ok);
                    emit(law_name, wl.name, op, rep, batches, pool.size(), 0.0, checksum,
                         unchanged ? "1" : "0", probe_ok ? "1" : "0", untouched ? "1" : "0", semantics, "batch");
                }
            }
        }
    }
    out.flush();

    // Verification pass: untimed, one evaluation per pool input / history step.
    if (!verify_path.empty()) {
        std::ofstream vout(verify_path);
        vout.precision(17);
        vout << "law,workload,kind,index,exx,eyy,gamma_xy,plastic,sx,sy,txy,q,"
                "ref_sx,ref_sy,ref_txy,ref_con3d_sx,ref_con3d_sy,ref_con3d_txy,"
                "eq_plastic_strain,plastic_strain_xyz,plastic_dissipation,"
                "total_calls,elastic_calls,plastic_calls,substepped_calls,total_substeps,"
                "max_substep_depth,tangent_fallbacks\n";
        for (const Workload& wl : workloads) {
            for (const std::string& law_name : laws) {
                if (!has_law(law_name)) continue;
                auto point = MakePoint(law_name, wl);
                point->SetOptions(true, true);
                std::size_t idx = 0;
                for (const Input& in_ : wl.trials) {
                    point->SetStrain(in_.strain);
                    point->Evaluate();
                    double q = std::sqrt(point->stress[0] * point->stress[0] - point->stress[0] * point->stress[1]
                                         + point->stress[1] * point->stress[1] + 3.0 * point->stress[2] * point->stress[2]);
                    vout << law_name << ',' << wl.name << ",trial," << idx++ << ',' << in_.strain[0] << ','
                         << in_.strain[1] << ',' << in_.strain[2] << ',' << (in_.plastic ? 1 : 0) << ','
                         << point->stress[0] << ',' << point->stress[1] << ',' << point->stress[2] << ',' << q << ','
                         << in_.ref_stress[0] << ',' << in_.ref_stress[1] << ',' << in_.ref_stress[2] << ','
                         << in_.ref_con3d[0] << ',' << in_.ref_con3d[1] << ',' << in_.ref_con3d[2] << ','
                         << ObservablesString(*point->law) << ',' << DiagnosticsString(*point->law) << "\n";
                }
                idx = 0;
                for (const Input& in_ : wl.history) {
                    point->SetStrain(in_.strain);
                    point->Evaluate();
                    point->Finalize();
                    double q = std::sqrt(point->stress[0] * point->stress[0] - point->stress[0] * point->stress[1]
                                         + point->stress[1] * point->stress[1] + 3.0 * point->stress[2] * point->stress[2]);
                    vout << law_name << ',' << wl.name << ",history," << idx++ << ',' << in_.strain[0] << ','
                         << in_.strain[1] << ',' << in_.strain[2] << ',' << (in_.plastic ? 1 : 0) << ','
                         << point->stress[0] << ',' << point->stress[1] << ',' << point->stress[2] << ',' << q << ','
                         << in_.ref_stress[0] << ',' << in_.ref_stress[1] << ',' << in_.ref_stress[2] << ','
                         << in_.ref_con3d[0] << ',' << in_.ref_con3d[1] << ',' << in_.ref_con3d[2] << ','
                         << ObservablesString(*point->law) << ',' << DiagnosticsString(*point->law) << "\n";
                }
            }
        }
        vout.flush();
    }

    // Refinement (accuracy-vs-cost) mode, retained from Task 05: uniaxial strain
    // 0 -> 0.002 in n committed increments.
    if (!refinements.empty() && !refinement_path.empty()) {
        std::ofstream rout(refinement_path);
        rout.precision(17);
        rout << "law,n_increments,total_seconds,ns_per_increment,sx,sy,txy,q,checksum\n";
        for (const std::string& law_name : laws) {
            if (!has_law(law_name)) continue;
            Workload empty;
            for (int n : refinements) {
                for (int rep = 0; rep < 3; ++rep) {
                    auto point = MakePoint(law_name, empty);
                    double checksum = 0.0;
                    double t0 = Now();
                    for (int k = 1; k <= n; ++k) {
                        double s[3] = {0.002 * k / n, 0.0, 0.0};
                        point->SetStrain(s);
                        point->SetOptions(true, true);
                        point->Evaluate();
                        point->Finalize();
                        checksum += point->stress[0] + point->stress[1] + point->stress[2];
                    }
                    double t1 = Now();
                    double q = std::sqrt(point->stress[0] * point->stress[0] - point->stress[0] * point->stress[1]
                                         + point->stress[1] * point->stress[1]);
                    rout << law_name << ',' << n << ',' << (t1 - t0) << ',' << (t1 - t0) * 1e9 / n << ','
                         << point->stress[0] << ',' << point->stress[1] << ',' << point->stress[2] << ',' << q << ','
                         << checksum << " #rep" << rep << "\n";
                }
            }
        }
        rout.flush();
    }
    return 0;
}
