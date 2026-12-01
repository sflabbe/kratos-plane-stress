// Task 05 — native constitutive benchmark for the three-component plane-stress
// J2 laws (S235, H = 0) on the pinned Kratos v10.4.3 Release build
// (96bad120e292818e24589cb5edc5a1237c89c550).
//
// Compares, in one C++ process with the Python interpreter excluded from the
// timed region:
//   stock   : SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises
//             (GenericSmallStrainIsotropicPlasticityPlaneStress with the generic
//             plasticity integrator, default second-order numerical tangent)
//   j2      : PlaneStressJ2ElastoPlasticLaw (constrained 3D, H = 0)
//   projected: PlaneStressJ2ProjectedLaw (analytical tangent)
//
// Measured operations (per law, per workload):
//   stress    : CalculateMaterialResponsePK2 with COMPUTE_STRESS only
//   tangent   : CalculateMaterialResponsePK2 with COMPUTE_CONSTITUTIVE_TENSOR only
//   combined  : both flags (for the projected law this intentionally does NOT
//               merge the two Integrate calls; a tangent-only request does not
//               write the stress vector — documented production behavior)
//   finalize  : FinalizeMaterialResponsePK2 over the pool, one fresh point per
//               repetition (each call has a new target)
//   finalize_repeat : FinalizeMaterialResponsePK2 on one repeated input
//   increment : accepted history (workload H): per step, timed
//               combined evaluation and timed finalization reported separately
//   empty     : harness overhead loop (no law call), reported, not subtracted
//   refinement: uniaxial-strain path 0 -> 0.002 in n committed increments
//
// Fixed-history trial loops never finalize, and the committed history is
// checksummed before/after to prove trial calls do not modify it.
//
// Usage:
//   constitutive_benchmark --workload-dir DIR [--laws stock,j2,projected]
//       [--ops stress,tangent,combined,finalize,finalize_repeat,increment,empty]
//       [--reps 7] [--batches 30] [--out timing.csv] [--verify verify.csv]
//       [--refinement n1,n2,...] [--out-refinement refinement.csv]
// Workload files are written by scripts/generate_constitutive_workloads.py.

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

    double HistoryChecksum()
    {
        // Committed-history observables: equivalent plastic strain and the
        // plastic strain vector, where the law exposes them.
        double sum = 0.0;
        if (law->Has(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)) {
            sum += law->GetValue(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN, sum);
        }
        if (law->Has(EQUIVALENT_PLASTIC_STRAIN)) {
            double a = 0.0;
            sum += law->GetValue(EQUIVALENT_PLASTIC_STRAIN, a);
        }
        if (law->Has(SHELL_CL_PLASTIC_STRAIN_VECTOR)) {
            Vector v(3);
            law->GetValue(SHELL_CL_PLASTIC_STRAIN_VECTOR, v);
            for (unsigned i = 0; i < 3; ++i) sum += v[i];
        }
        if (law->Has(PLASTIC_STRAIN_VECTOR)) {
            Vector v(3);
            law->GetValue(PLASTIC_STRAIN_VECTOR, v);
            for (unsigned i = 0; i < 3; ++i) sum += v[i];
        }
        return sum;
    }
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

} // namespace Kratos

int main(int argc, char** argv)
{
    using namespace Kratos;
    std::string workload_dir, out_path = "-", verify_path = "", refinement_path = "";
    std::vector<std::string> laws = {"stock", "j2", "projected"};
    std::vector<std::string> ops = {"stress", "tangent", "combined", "finalize", "finalize_repeat", "increment", "empty"};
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

    // Workloads: all CSVs in the dir except workloads.json.
    std::vector<Workload> workloads;
    for (auto& entry : std::filesystem::directory_iterator(workload_dir)) {
        if (entry.path().extension() == ".csv") {
            workloads.push_back(LoadWorkload(entry.path().string(), entry.path().stem().string()));
        }
    }
    std::sort(workloads.begin(), workloads.end(), [](const Workload& a, const Workload& b) { return a.name < b.name; });

    std::ofstream out(out_path == "-" ? "/dev/stdout" : out_path);
    out << "law,workload,op,rep,batch,calls,seconds,ns_per_call,checksum,history_unchanged\n";
    out.precision(17);

    auto has_op = [&](const std::string& o) { return std::find(ops.begin(), ops.end(), o) != ops.end(); };
    auto has_law = [&](const std::string& l) { return std::find(laws.begin(), laws.end(), l) != laws.end(); };

    std::size_t law_counter = 0;
    for (const Workload& wl : workloads) {
        const std::vector<Input>& pool = !wl.trials.empty() ? wl.trials : wl.history;
        for (const std::string& law_name : laws) {
            if (!has_law(law_name)) continue;
            ++law_counter;
            for (int rep = 0; rep < reps; ++rep) {
                // Alternate measurement order across repetitions to decorrelate
                // from drift: rotate the op list by rep.
                std::vector<std::string> rep_ops = ops;
                std::rotate(rep_ops.begin(), rep_ops.begin() + (rep % (int)rep_ops.size()), rep_ops.end());
                for (const std::string& op : rep_ops) {
                    if (!has_op(op)) continue;
                    auto point = MakePoint(law_name, wl); // setup outside the timed region
                    double checksum = 0.0;
                    bool stress_op = op == "stress" || op == "combined" || op == "increment" || op == "verify";
                    bool tangent_op = op == "tangent" || op == "combined" || op == "increment";
                    if (op == "empty") {
                        for (int b = 0; b < batches; ++b) {
                            double t0 = Now();
                            for (const Input& in_ : pool) {
                                point->SetStrain(in_.strain);
                                checksum += in_.strain[0] + in_.q_trial;
                            }
                            double t1 = Now();
                            out << law_name << ',' << wl.name << ',' << op << ',' << rep << ',' << b << ','
                                << pool.size() << ',' << (t1 - t0) << ',' << (t1 - t0) * 1e9 / pool.size()
                                << ',' << checksum << ",na\n";
                        }
                        continue;
                    }
                    if (op == "finalize" || op == "finalize_repeat") {
                        // Options must be set before any response/finalize call:
                        // without USE_ELEMENT_PROVIDED_STRAIN the law would try to
                        // derive the strain from an unset deformation gradient.
                        point->SetOptions(true, false);
                        // Warm-up (untimed), then timed finalize-only batches.
                        point->SetStrain(pool[0].strain);
                        point->Evaluate();
                        point->Finalize();
                        for (int b = 0; b < batches; ++b) {
                            double t0 = Now();
                            for (std::size_t k = 0; k < pool.size(); ++k) {
                                const Input& in_ = op == "finalize" ? pool[k] : pool[0];
                                point->SetStrain(in_.strain);
                                point->Finalize();
                                checksum += point->stress[0] + point->stress[1] + point->stress[2];
                            }
                            double t1 = Now();
                            out << law_name << ',' << wl.name << ',' << op << ',' << rep << ',' << b << ','
                                << pool.size() << ',' << (t1 - t0) << ',' << (t1 - t0) * 1e9 / pool.size()
                                << ',' << checksum << ",na\n";
                        }
                        continue;
                    }
                    if (op == "increment") {
                        if (wl.history.empty()) continue; // accepted-increment op only on workload H
                        // Accepted history: timed combined eval + timed finalize per step.
                        double t_eval = 0.0, t_fin = 0.0;
                        double t0 = Now();
                        for (const Input& in_ : wl.history) {
                            point->SetStrain(in_.strain);
                            point->SetOptions(true, true);
                            double a0 = Now();
                            point->Evaluate();
                            double a1 = Now();
                            point->Finalize();
                            double a2 = Now();
                            t_eval += a1 - a0;
                            t_fin += a2 - a1;
                            checksum += point->stress[0] + point->stress[1] + point->stress[2];
                        }
                        double t1 = Now();
                        std::size_t n = wl.history.size();
                        out << law_name << ',' << wl.name << ",increment_eval," << rep << ",0," << n << ','
                            << t_eval << ',' << t_eval * 1e9 / n << ',' << checksum << ",na\n";
                        out << law_name << ',' << wl.name << ",increment_finalize," << rep << ",0," << n << ','
                            << t_fin << ',' << t_fin * 1e9 / n << ',' << checksum << ",na\n";
                        out << law_name << ',' << wl.name << ",increment_total," << rep << ",0," << n << ','
                            << (t1 - t0) << ',' << (t1 - t0) * 1e9 / n << ',' << checksum << ",na\n";
                        continue;
                    }
                    // Fixed-history trial evaluation. Committed-history probe:
                    // re-evaluate pool[0] after all batches; if the committed
                    // state was untouched, the response is bitwise identical to
                    // the warm-up response (law-agnostic, public interface only;
                    // note the j2 law's GetValue(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
                    // exposes the TRIAL value, so a GetValue checksum is not a
                    // valid committed-state probe for it).
                    point->SetOptions(stress_op, tangent_op);
                    double probe[3] = {0.0, 0.0, 0.0};
                    // Warm-up batch, untimed.
                    for (std::size_t k = 0; k < pool.size(); ++k) {
                        point->SetStrain(pool[k].strain);
                        point->Evaluate();
                        if (k == 0) {
                            probe[0] = point->stress[0]; probe[1] = point->stress[1]; probe[2] = point->stress[2];
                        }
                        checksum += point->stress[0];
                    }
                    for (int b = 0; b < batches; ++b) {
                        double t0 = Now();
                        for (const Input& in_ : pool) {
                            point->SetStrain(in_.strain);
                            point->Evaluate();
                            checksum += point->stress[0] + point->stress[1] + point->stress[2]
                                        + point->tangent(0, 0) + point->tangent(2, 2);
                        }
                        double t1 = Now();
                        out << law_name << ',' << wl.name << ',' << op << ',' << rep << ',' << b << ','
                            << pool.size() << ',' << (t1 - t0) << ',' << (t1 - t0) * 1e9 / pool.size()
                            << ',' << checksum << ",na\n";
                    }
                    point->SetStrain(pool[0].strain);
                    point->Evaluate();
                    const bool unchanged = point->stress[0] == probe[0] && point->stress[1] == probe[1]
                                           && point->stress[2] == probe[2];
                    out << law_name << ',' << wl.name << ',' << op << ',' << rep << ',' << batches << ','
                        << pool.size() << ",0,0," << checksum << ',' << (unchanged ? 1 : 0) << "\n";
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
                         << DiagnosticsString(*point->law) << "\n";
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
                         << DiagnosticsString(*point->law) << "\n";
                }
            }
        }
        vout.flush();
    }

    // Refinement (accuracy-vs-cost) mode: uniaxial strain 0 -> 0.002 in n steps.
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
