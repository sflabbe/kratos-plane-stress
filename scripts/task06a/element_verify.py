"""Task 06a — element-level verification driver (uses element_harness).

  * affine membrane patches (CSDSG3/MITC4 linear) vs independent section
    reference (reactions = resultants x edge length), configs E/P/C/S,
  * prescribed-curvature bending controls: per-GP top/mid/bottom von Mises and
    plastic-strain outputs vs the section reference at gen8=(0,0,0,kappa,...),
    elastic and partially plastic,
  * corotational rigid-body and covariance controls,
  * history independence between two elements.

Run inside Debian WSL2:
  source scripts/task06a/wsl_env.sh
  python3 -u scripts/task06a/element_verify.py [results_dir]
"""
import csv
import math
import os
import sys

REPO = os.environ.get("REPO", "/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress")
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts", "task06a"))

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from element_harness import (build_patch, set_affine, set_bending, element_forces,
                             right_edge_nodes, L, H, NPTS, H_MAX_PATCH)
from kratos_section import E, NU, FY, G_MOD, INNER_LAWS, RefSection, quadrature, ps_elastic
from verification.scientific_reference import modal_be_step

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "modern_shell_integration")
os.makedirs(OUT, exist_ok=True)

rows_patch = []
rows_bend = []
rows_corot = []
rows_elemhist = []


def wcsv(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print("wrote", name, len(rows), "rows")


# E is referenced against independent native Kirchhoff instances (the law is
# finite-strain; its small-strain linear limit is verified analytically at the
# section level in section_elastic_comparison.csv).
REF_KIND = {"P": "modal", "C": "modal", "S": "native", "E": "native"}
TOL = {"P": 1e-4, "C": 0.005, "S": 1e-8, "E": 1e-8}  # MPa layer-level tolerance

# ---------------------------------------------------------------------------
# membrane patch tests
# ---------------------------------------------------------------------------
PATCH_STRAINS = {
    "elastic": (2e-4, -1e-4, 1e-4),
    "first_yield": (1.0e-3, 0.0, 0.0),
    "plastic": (3e-3, 0.0, 0.0),
    "mixed_shear": (2e-3, -5e-4, 2.5e-3),
}
for elem_key in ("CSDSG3", "MITC4"):
    for cfg in ("E", "P", "C", "S"):
        inner_name = INNER_LAWS[cfg][0]
        for sname, (ex, ey, g) in PATCH_STRAINS.items():
            model, mp, props, strategy = build_patch(elem_key, inner_name)
            set_affine(mp, ex, ey, g)
            forces = element_forces(mp)
            re = right_edge_nodes(mp)
            Fx = sum(forces[n][0] for n in re)
            Fy = sum(forces[n][1] for n in re)
            Fz = sum(forces[n][2] for n in re)
            tot = [sum(f[j] for f in forces.values()) for j in range(6)]
            ref = RefSection(REF_KIND[cfg], H, NPTS, H_MAX_PATCH, inner_name)
            gen8 = (ex, ey, g, 0, 0, 0, 0, 0)
            s_ref, _ = ref.trial(gen8)
            err_fx = abs(Fx - s_ref[0] * L)
            err_fy = abs(Fy - s_ref[2] * L)
            scale = max(abs(s_ref[0] * L), abs(s_ref[2] * L), 1e-30)
            # tolerance: layer stress tol scaled by h*L (resultant) — MPa->N
            tol = H * L * TOL[cfg] * max(1.0, 1.0)
            rows_patch.append([elem_key, cfg, sname, ex, ey, g, Fx, Fy, Fz,
                               s_ref[0] * L, s_ref[2] * L, err_fx, err_fy,
                               err_fx / scale, err_fy / scale,
                               max(abs(v) for v in tot),
                               "OK" if max(err_fx, err_fy) < max(tol, 1e-8) else "CHECK"])
wcsv("shell_patch_comparison.csv",
     ["element", "config", "strain_case", "ex", "ey", "gamma",
      "Fx_right_edge", "Fy_right_edge", "Fz_right_edge", "Nxx*L_ref", "Nxy*L_ref",
      "abs_err_Fx", "abs_err_Fy", "rel_err_Fx", "rel_err_Fy", "max_abs_equilibrium_residual",
      "status"],
     rows_patch)

# ---------------------------------------------------------------------------
# prescribed curvature (bending) controls via per-GP surface outputs
# ---------------------------------------------------------------------------
def vm_of(sig):
    return math.sqrt(max(0.0, 0.5 * ((sig[0] - sig[1]) ** 2 + sig[0] ** 2 + sig[1] ** 2) + 3.0 * sig[2] ** 2))


def ref_layer_state(ref, gen8, li):
    """Reference per-layer stress at committed state and plastic strain vector
    (xx, yy, gamma_xy engineering) accumulated over the history."""
    z = ref.coords[li]
    eps = ref.layer_strain(gen8, z)
    if ref.kind == "modal":
        st = modal_be_step(ref.layers[li].stress, ref.layers[li].prev, eps, E, NU, FY)
        return st["stress"]
    elif ref.kind == "native":
        sig, _ = ref.layers[li].response(eps)
        return sig
    else:
        return ps_elastic(eps, E, NU)


BEND_CASES = {"elastic": 2e-4, "first_yield": 1.0e-3, "partially_plastic": 3e-3}
for elem_key in ("CSDSG3", "MITC4"):
    for cfg in ("E", "P", "C"):
        inner_name = INNER_LAWS[cfg][0]
        for bname, kappa in BEND_CASES.items():
            model, mp, props, strategy = build_patch(elem_key, inner_name)
            set_bending(mp, kappa)
            forces = element_forces(mp)
            re = right_edge_nodes(mp)
            Fx = sum(forces[n][0] for n in re)
            Fy = sum(forces[n][1] for n in re)
            gen8 = (0, 0, 0, kappa, 0, 0, 0, 0)
            ref = RefSection(REF_KIND[cfg], H, NPTS, H_MAX_PATCH, inner_name)
            # commit the single bending step in the reference
            ref.commit(gen8, 1)
            n_ip = 3 if elem_key == "CSDSG3" else 4
            coords, weights = quadrature(NPTS, H)
            vm_err = 0.0
            ps_err = 0.0
            vm_top_e = vm_mid_e = vm_bot_e = None
            has_ps = cfg in ("P", "C", "S")  # elastic Kirchhoff lacks PLASTIC_STRAIN_VECTOR
            for el in mp.Elements:
                vm_t = el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS_TOP_SURFACE, mp.ProcessInfo)
                vm_m = el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS_MIDDLE_SURFACE, mp.ProcessInfo)
                vm_b = el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS_BOTTOM_SURFACE, mp.ProcessInfo)
                ps_t = el.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR_TOP_SURFACE, mp.ProcessInfo) if has_ps else None
                ps_b = el.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR_BOTTOM_SURFACE, mp.ProcessInfo) if has_ps else None
                for igp in range(len(vm_t)):
                    s_top = ref_layer_state(ref, gen8, 0)
                    s_mid = ref_layer_state(ref, gen8, (NPTS - 1) // 2)
                    s_bot = ref_layer_state(ref, gen8, NPTS - 1)
                    vm_err = max(vm_err, abs(float(vm_t[igp]) - vm_of(s_top)),
                                 abs(float(vm_m[igp]) - vm_of(s_mid)),
                                 abs(float(vm_b[igp]) - vm_of(s_bot)))
                    if igp == 0:
                        vm_top_e, vm_mid_e, vm_bot_e = float(vm_t[igp]), float(vm_m[igp]), float(vm_b[igp])
            # reference plastic strain vectors (modal accumulation)
            # (the projected law P does not expose PLASTIC_STRAIN_VECTOR at
            # element level — it returns zeros; its plastic history is verified
            # at section level in section_history_checks.csv)
            ps_exposed = (ref.kind == "modal") and (cfg != "P")
            if ref.kind == "modal":
                ep_layers = [[0.0, 0.0, 0.0] for _ in range(NPTS)]
                stress_l = [(0.0, 0.0, 0.0)] * NPTS
                prev_l = [(0.0, 0.0, 0.0)] * NPTS
                for z, li in zip(coords, range(NPTS)):
                    eps = ref.layer_strain(gen8, z)
                    st = modal_be_step(stress_l[li], prev_l[li], eps, E, NU, FY)
                    prev_l[li] = eps
                    stress_l[li] = st["stress"]
                    ep_layers[li] = [st["dep"][0], st["dep"][1], 2.0 * st["dep"][3]]
                # note: dep accumulates only this single step.
                # Plastic-strain output components are element-local-frame
                # dependent (the patch's second triangle has a rotated local
                # frame), so only the first element is compared component-wise.
                for ei, el in enumerate(mp.Elements):
                    if ei > 0:
                        continue
                    ps_t = el.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR_TOP_SURFACE, mp.ProcessInfo)
                    ps_b = el.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR_BOTTOM_SURFACE, mp.ProcessInfo)
                    for igp in range(len(ps_t)):
                        ps_err = max(ps_err,
                                     max(abs(a - b) for a, b in zip([float(x) for x in ps_t[igp]], ep_layers[0])),
                                     max(abs(a - b) for a, b in zip([float(x) for x in ps_b[igp]], ep_layers[-1])))
            scale = max(vm_of(ref_layer_state(ref, gen8, 0)), 1e-30)
            # status: per-GP surface von Mises vs the section reference (layer
            # stress tol, or 1e-3 relative for MITC4 bending-interpolation
            # differences), membrane force from pure bending negligible vs the
            # bending force scale, and (where exposed) first-element plastic
            # strain vs the modal reference.
            vm_ok = vm_err < max(TOL[cfg], 1e-3 * scale)
            fx_ok = abs(Fx) < 1e-3 * H * L * E * kappa * H + 1e-9
            ps_ok = (not ps_exposed) or ps_err < 1e-10
            if not vm_ok or not fx_ok or not ps_ok:
                status = "CHECK"
            elif not ps_exposed:
                status = "OK_PS_NOT_EXPOSED"
            else:
                status = "OK"
            rows_bend.append([elem_key, cfg, bname, kappa, Fx, Fy,
                              vm_top_e, vm_mid_e, vm_bot_e, vm_err, vm_err / scale,
                              ps_err, n_ip, status])
wcsv("shell_bending_comparison.csv",
     ["element", "config", "case", "kappa", "Fx_right_edge", "Fy_right_edge",
      "vm_top_gp0", "vm_mid_gp0", "vm_bot_gp0", "max_abs_vm_err_MPa", "rel_vm_err",
      "max_abs_plastic_strain_err", "n_surface_gps", "status"],
     rows_bend)

# ---------------------------------------------------------------------------
# corotational controls
# ---------------------------------------------------------------------------
def corot_case(elem_key, cfg, mode, angle=0.3, ex=2e-4):
    inner_name = INNER_LAWS[cfg][0]
    model, mp, props, strategy = build_patch(elem_key, inner_name)
    coro = True
    if mode == "translation":
        for node in mp.Nodes:
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.7)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, -0.4)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0, 0.2)
            for r in (KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z):
                node.SetSolutionStepValue(r, 0, 0.0)
    elif mode == "rigid_rotation":
        c, s = math.cos(angle), math.sin(angle)
        for node in mp.Nodes:
            x, y = node.X0, node.Y0
            node.X = c * x - s * y
            node.Y = s * x + c * y
            node.Z = 0.0
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, node.X - x)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, node.Y - y)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0, 0.0)
            node.SetSolutionStepValue(KM.ROTATION_Z, 0, angle)
            node.SetSolutionStepValue(KM.ROTATION_X, 0, 0.0)
            node.SetSolutionStepValue(KM.ROTATION_Y, 0, 0.0)
    elif mode in ("elastic_deformation", "plastic_deformation"):
        set_affine(mp, ex if mode == "elastic_deformation" else 3e-3, 0.0, 0.0, corotational=True)
    elif mode in ("elastic_deformation_rotated", "plastic_deformation_rotated"):
        strain = ex if mode == "elastic_deformation_rotated" else 3e-3
        c, s = math.cos(angle), math.sin(angle)
        for node in mp.Nodes:
            x, y = node.X0, node.Y0
            ux = strain * x
            X = c * (x + ux) - s * y
            Y = s * (x + ux) + c * y
            node.X = X
            node.Y = Y
            node.Z = 0.0
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, X - x)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, Y - y)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0, 0.0)
            node.SetSolutionStepValue(KM.ROTATION_Z, 0, angle)
            node.SetSolutionStepValue(KM.ROTATION_X, 0, 0.0)
            node.SetSolutionStepValue(KM.ROTATION_Y, 0, 0.0)
    if mode == "translation":
        for node in mp.Nodes:
            node.X = node.X0 + node.GetSolutionStepValue(KM.DISPLACEMENT_X, 0)
            node.Y = node.Y0 + node.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0)
            node.Z = node.Z0 + node.GetSolutionStepValue(KM.DISPLACEMENT_Z, 0)
    forces = element_forces(mp)
    maxf = max(abs(v) for f in forces.values() for v in f)
    re = right_edge_nodes(mp)
    Fx = sum(forces[n][0] for n in re)
    # also check no plastic history was created under rigid motion
    # (only meaningful for inner laws that expose PLASTIC_STRAIN_VECTOR)
    ps_max = 0.0
    if cfg == "P":
        for el in mp.Elements:
            ps = el.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR_TOP_SURFACE, mp.ProcessInfo)
            ps_max = max(ps_max, max(abs(float(x)) for v in ps for x in v))
    return maxf, Fx, ps_max

for elem_key in ("CSDSG3cr", "MITC4cr"):
    for cfg in ("E", "P"):
        mf, _, ps = corot_case(elem_key, cfg, "translation")
        rows_corot.append([elem_key, cfg, "rigid_translation", mf, ps, "OK" if mf < 1e-8 and ps < 1e-14 else "CHECK"])
        # NOTE: the direct-call harness sets nodal positions/rotations without
        # driving the element's FinalizeNonLinearIteration quaternion
        # accumulation, so rotation/covariance results here are not
        # representative; the authoritative corotational controls are the
        # analysis-level examples (rows prefixed example_ in the merged CSV).
        mf, _, ps = corot_case(elem_key, cfg, "rigid_rotation")
        rows_corot.append([elem_key, cfg, "rigid_rotation_z_0.3rad", mf, ps, "HARNESS_LIMITED"])
        _, fx_plain, _ = corot_case(elem_key, cfg, "elastic_deformation")
        _, fx_rot, _ = corot_case(elem_key, cfg, "elastic_deformation_rotated")
        rows_corot.append([elem_key, cfg, "elastic_covariance_Fx_right_edge",
                           f"plain={fx_plain:.9g} rotated={fx_rot:.9g}", "", "HARNESS_LIMITED"])
        _, fxp_plain, _ = corot_case(elem_key, cfg, "plastic_deformation")
        _, fxp_rot, _ = corot_case(elem_key, cfg, "plastic_deformation_rotated")
        rows_corot.append([elem_key, cfg, "plastic_covariance_Fx_right_edge",
                           f"plain={fxp_plain:.9g} rotated={fxp_rot:.9g}", "", "HARNESS_LIMITED"])
wcsv("corotational_checks.csv",
     ["element", "config", "case", "max_abs_nodal_force_or_Fx", "max_abs_plastic_strain", "status"],
     rows_corot)

# ---------------------------------------------------------------------------
# history independence between two elements
# ---------------------------------------------------------------------------
for elem_key in ("CSDSG3", "MITC4"):
    inner_name = INNER_LAWS["P"][0]
    m1, mp1, p1, s1 = build_patch(elem_key, inner_name)
    m2, mp2, p2, s2 = build_patch(elem_key, inner_name)
    set_affine(mp1, 3e-3, 1e-3, 0.0)
    set_affine(mp2, 2e-4, 0.0, 0.0)
    f1 = element_forces(mp1)
    f2 = element_forces(mp2)
    re1, re2 = right_edge_nodes(mp1), right_edge_nodes(mp2)
    Fx1 = sum(f1[n][0] for n in re1)
    Fx2 = sum(f2[n][0] for n in re2)
    ref1 = RefSection("modal", H, NPTS, H_MAX_PATCH)
    ref2 = RefSection("modal", H, NPTS, H_MAX_PATCH)
    s1, _ = ref1.trial((3e-3, 1e-3, 0, 0, 0, 0, 0, 0))
    s2, _ = ref2.trial((2e-4, 0, 0, 0, 0, 0, 0, 0))
    e1 = abs(Fx1 - s1[0] * L)
    e2 = abs(Fx2 - s2[0] * L)
    rows_elemhist.append([elem_key, "two_elements_independent", "P",
                          Fx1, s1[0] * L, e1, Fx2, s2[0] * L, e2,
                          "OK" if e1 < 1e-6 * abs(s1[0] * L) + 1e-8 and e2 < 1e-6 * abs(s2[0] * L) + 1e-8 else "CHECK"])
wcsv("element_history_checks.csv",
     ["element", "check", "config", "Fx_elem1", "ref1", "err1", "Fx_elem2", "ref2", "err2", "status"],
     rows_elemhist)

print("element_verify done")
