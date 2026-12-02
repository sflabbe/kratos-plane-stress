// Task 05b — native probe for the initial-state response contract (Sec 8.1)
// of PlaneStressJ2ProjectedLaw. The pinned v10.4.3 Python bindings do not
// expose ConstitutiveLaw::SetInitialState / InitialState, so this contract is
// exercised natively. The same executable is built against the baseline and
// the optimized ShellConstitutiveLawsApplication installs; outputs are dumped
// with %.17g and compared bitwise.
//
// Checked contract (pinned base ElasticIsotropic3D::CalculateMaterialResponsePK2,
// applications/StructuralMechanicsApplication/custom_constitutive/elastic_isotropic_3d.cpp):
//   - the caller's strain vector gets the initial strain SUBTRACTED exactly once
//   - the externally returned stress gets the initial stress ADDED exactly once
//   - the internal trial stress (VON_MISES_STRESS observable) remains the pure
//     return-map result, without the initial stress
//   - single-output and no-output paths keep the inherited behavior
//   - finalization commits the return-map state at the effective target
//     (element strain minus initial strain)
//
// Usage: task05b_initial_state_probe --out probe.csv

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <utility>

#include "includes/kernel.h"
#include "includes/constitutive_law.h"
#include "includes/initial_state.h"
#include "includes/properties.h"
#include "includes/process_info.h"
#include "includes/node.h"
#include "geometries/triangle_3d_3.h"

#include "shell_constitutive_laws_application.h"
#include "shell_constitutive_laws_application_variables.h"
#include "structural_mechanics_application_variables.h"
#include "custom_constitutive/plane_stress_j2_projected_law.h"

namespace Kratos
{

static constexpr double E = 210000.0, NU = 0.3, FY = 235.0;

struct ProbePoint
{
    ConstitutiveLaw::Pointer law;
    Geometry<Node>::Pointer geom;
    Properties props;
    ProcessInfo info;
    Vector strain, stress;
    Matrix tangent;
    Matrix Fmat;
    ConstitutiveLaw::Parameters params;

    ProbePoint()
        : geom(MakeGeom()), props(1), strain(3), stress(3), tangent(3, 3, false),
          Fmat(3, 3, false), params(*geom, props, info)
    {
        info.SetValue(DOMAIN_SIZE, 3);
        info.SetValue(STEP, 2);
        info.SetValue(NL_ITERATION_NUMBER, 1);
        props.SetValue(YOUNG_MODULUS, E);
        props.SetValue(POISSON_RATIO, NU);
        props.SetValue(YIELD_STRESS, FY);
        Vector shape(3);
        for (unsigned i = 0; i < 3; ++i) shape[i] = 1.0 / 3.0;
        law = ConstitutiveLaw::Pointer(new PlaneStressJ2ProjectedLaw());
        law->InitializeMaterial(props, *geom, shape);
        if (law->Check(props, *geom, info) != 0) KRATOS_ERROR << "Check failed" << std::endl;
        params.SetStrainVector(strain);
        params.SetStressVector(stress);
        params.SetConstitutiveMatrix(tangent);
        params.SetShapeFunctionsValues(shape);
        params.SetOptions(Flags());
    }

    static Geometry<Node>::Pointer MakeGeom()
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

    void SetStrain(double a, double b, double c) { strain[0] = a; strain[1] = b; strain[2] = c; }

    void SetOptions(bool element_strain, bool stress_flag, bool tangent_flag)
    {
        Flags options;
        options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, element_strain);
        options.Set(ConstitutiveLaw::COMPUTE_STRESS, stress_flag);
        options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, tangent_flag);
        params.SetOptions(options);
    }
};

static void SetInitialState(ConstitutiveLaw& rLaw, const double eps0[3], const double sig0[3])
{
    auto initial = make_intrusive<InitialState>(3);
    Vector e(3), s(3);
    for (int i = 0; i < 3; ++i) { e[i] = eps0[i]; s[i] = sig0[i]; }
    initial->SetInitialStrainVector(e);
    initial->SetInitialStressVector(s);
    rLaw.SetInitialState(initial);
}

static double VonMises(const Vector& rS)
{
    return std::sqrt(std::max(rS[0] * rS[0] - rS[0] * rS[1] + rS[1] * rS[1] + 3.0 * rS[2] * rS[2], 0.0));
}

} // namespace Kratos

int main(int argc, char** argv)
{
    using namespace Kratos;
    std::string out_path = "-";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--out") out_path = argv[++i];
    }
    Kernel kernel;
    kernel.ImportApplication(std::make_shared<KratosShellConstitutiveLawsApplication>());

    std::ofstream out(out_path == "-" ? "/dev/stdout" : out_path);
    out.precision(17);
    out << "scenario,measure,element_strain,stress_flag,tangent_flag,exx,eyy,gamma,"
           "sx,sy,txy,q,vmm,eqps,psx,psy,pgamma,diss\n";

    const double targets[][3] = {
        {0.0002, 0.0, 0.0}, {0.0022, 0.002, 0.0026}, {0.0025, 0.0008, 0.0008},
        {-0.002, 0.0, -0.001}, {0.005, -0.002, 0.001},
    };
    const double preload[][3] = {{0.002, 0.0, 0.0}, {0.0026, 0.0008, 0.0008}};
    const char* measures[] = {"PK2", "PK1", "Kirchhoff", "Cauchy"};
    const double eps0[3] = {0.0005, -0.0002, 0.0003};
    const double sig0[3] = {10.0, -5.0, 2.0};

    auto emit = [&](const char* scenario, const char* measure, bool es, bool sf, bool tf,
                    const double t[3], ProbePoint& p) {
        double q = VonMises(p.stress);
        double vmm = 0.0;
        p.law->GetValue(VON_MISES_STRESS, vmm);
        Vector psv(3);
        p.law->GetValue(SHELL_CL_PLASTIC_STRAIN_VECTOR, psv);
        double eqps = 0.0, diss = 0.0;
        p.law->GetValue(SHELL_CL_EQUIVALENT_PLASTIC_STRAIN, eqps);
        p.law->GetValue(SHELL_CL_PLASTIC_DISSIPATION, diss);
        char buf[1024];
        std::snprintf(buf, sizeof(buf),
            "%s,%s,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
            scenario, measure, (int)es, (int)sf, (int)tf, t[0], t[1], t[2],
            p.stress[0], p.stress[1], p.stress[2], q, vmm, eqps, psv[0], psv[1], psv[2], diss);
        out << buf;
        out.flush();
    };

    auto eval_measure = [](ProbePoint& p, const std::string& m) {
        if (m == "PK2") p.law->CalculateMaterialResponsePK2(p.params);
        else if (m == "PK1") p.law->CalculateMaterialResponsePK1(p.params);
        else if (m == "Kirchhoff") p.law->CalculateMaterialResponseKirchhoff(p.params);
        else p.law->CalculateMaterialResponseCauchy(p.params);
    };
    auto run = [&](const char* scenario, ProbePoint& p, bool element_strain, const double F[3][3] = nullptr) {
        for (const char* m : measures) {
            for (const auto& t : targets) {
                for (auto flags : {std::make_pair(true, true), {true, false}, {false, true}, {false, false}}) {
                    p.SetOptions(element_strain, flags.first, flags.second);
                    if (F) {
                        // Parameters stores a raw pointer: the matrix must outlive the call.
                        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) p.Fmat(i, j) = F[i][j];
                        p.params.SetDeformationGradientF(p.Fmat);
                    }
                    p.SetStrain(t[0], t[1], t[2]);
                    try {
                        eval_measure(p, m);
                    } catch (const std::exception& e) {
                        std::fprintf(stderr, "FAIL scenario=%s measure=%s element_strain=%d stress=%d tangent=%d target=%.17g,%.17g,%.17g strain=%.17g,%.17g,%.17g err=%s\n",
                                     scenario, m, (int)element_strain, (int)flags.first, (int)flags.second,
                                     t[0], t[1], t[2], p.strain[0], p.strain[1], p.strain[2], e.what());
                        throw;
                    }
                    emit(scenario, m, element_strain, flags.first, flags.second, t, p);
                }
            }
        }
    };

    // 1. control: no initial state, virgin and preloaded
    {
        ProbePoint p;
        run("control_virgin", p, true);
        for (const auto& s : preload) {
            p.SetOptions(true, true, true);
            p.SetStrain(s[0], s[1], s[2]);
            p.law->CalculateMaterialResponsePK2(p.params);
            p.law->FinalizeMaterialResponsePK2(p.params);
        }
        run("control_preloaded", p, true);
    }
    // 2. initial strain only (initial stress vector left at zero)
    {
        ProbePoint p;
        const double zero3[3] = {0.0, 0.0, 0.0};
        SetInitialState(*p.law, eps0, zero3);
        run("initial_strain_virgin", p, true);
        for (const auto& s : preload) {
            p.SetOptions(true, true, true);
            p.SetStrain(s[0], s[1], s[2]);
            p.law->CalculateMaterialResponsePK2(p.params);
            p.law->FinalizeMaterialResponsePK2(p.params);
        }
        run("initial_strain_preloaded", p, true);
    }
    // 3. initial strain + initial stress
    {
        ProbePoint p;
        SetInitialState(*p.law, eps0, sig0);
        run("initial_strain_stress_virgin", p, true);
        for (const auto& s : preload) {
            p.SetOptions(true, true, true);
            p.SetStrain(s[0], s[1], s[2]);
            p.law->CalculateMaterialResponsePK2(p.params);
            p.law->FinalizeMaterialResponsePK2(p.params);
        }
        run("initial_strain_stress_preloaded", p, true);
        // finalize at a new target with initial state, then respond again
        ProbePoint p2;
        SetInitialState(*p2.law, eps0, sig0);
        p2.SetOptions(true, true, true);
        p2.SetStrain(0.0024, 0.0006, 0.0005);
        p2.law->CalculateMaterialResponsePK2(p2.params);
        p2.law->FinalizeMaterialResponsePK2(p2.params);
        run("initial_after_finalize", p2, true);
    }
    // 4. initial strain with internally calculated strain (F provided)
    {
        ProbePoint p;
        SetInitialState(*p.law, eps0, sig0);
        const double F[3][3] = {{1.0022, 0.0004, 0.0}, {0.0004, 1.0018, 0.0}, {0.0, 0.0, 1.0}};
        run("initial_F_virgin", p, false, F);
    }
    out.flush();
    return 0;
}
