"""Task 06a — section-level verification driver.

Runs the elastic / elastoplastic / tangent / history-ownership campaigns of
the modern shell section wrapper against independent references and writes
the deliverable CSVs into results/modern_shell_integration/.

Run inside Debian WSL2:
  source scripts/task06a/wsl_env.sh
  python3 -u scripts/task06a/section_verify.py [results_dir]
"""
import csv
import json
import math
import os
import sys

REPO = os.environ.get("REPO", "/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress")
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts", "task06a"))

import KratosMultiphysics as KM
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from kratos_section import (
    E, NU, FY, G_MOD, INNER_LAWS, SectionNative, RefSection, quadrature,
    stenberg_factor, elastic_section_matrix, env_record)
from verification.scientific_reference import modal_be_step, ps_elastic

H = 2.0           # section thickness [mm]
NPTS = 5          # default thickness integration points
H_MAX = math.sqrt(2.0)  # max edge of the unit right-triangle geometry used

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    REPO, "results", "modern_shell_integration")
os.makedirs(OUT, exist_ok=True)

rows_elastic = []
rows_plastic = []
rows_tangent = []
rows_history = []


def wcsv(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print("wrote", name, len(rows), "rows")


# ---------------------------------------------------------------------------
# 0. environment + interface audit
# ---------------------------------------------------------------------------
env = env_record()
env["repo_head_note"] = "working tree of the owner repo; see git status"
audit = {
    "environment": env,
    "registered_inner_laws": {},
    "wrapper": {},
    "quadrature_default_5": quadrature(NPTS, H),
    "stenberg_factor_h2_hmax_sqrt2": stenberg_factor(H, H_MAX),
    "notes": [
        "Wrapper: ThicknessIntegratedIsotropicConstitutiveLaw, VoigtSize=8 "
        "(3 membrane + 3 bending + 2 transverse shear), WorkingSpaceDimension=3.",
        "Inner laws: plane-stress, strain size 3 (xx, yy, engineering gamma_xy), "
        "WorkingSpaceDimension=2.",
        "Section strain map: eps(z) = [g0+z*g3, g1+z*g4, g2+z*g5], z from +h/2 "
        "(layer 0, top) to -h/2 (layer N-1, bottom).",
        "Resultants: N_i = sum w sigma_i, M_i = sum w z sigma_i; transverse "
        "shear elastic only: V = stenberg * G * gamma * sum(w).",
        "Thickness quadrature: composite Simpson, weights normalized to sum 1, "
        "physical weight = w*h; coordinates evenly spaced h/2 .. -h/2.",
        "Stenberg shear factor: (5/6) t^2 / (t^2 + 0.1 h_max^2), h_max = max "
        "reference edge length of the element geometry.",
        "Elements set COMPUTE_STRESS and COMPUTE_CONSTITUTIVE_TENSOR together "
        "with USE_ELEMENT_PROVIDED_STRAIN (CSDSG3 CalculateLocalSystem/LHS; "
        "MITC4 CalculateAll), so combined stress+tangent requests hit the fused "
        "Task 05b path of PlaneStressJ2ProjectedLaw.",
        "CSDSG3ThickShellLinearElement3D3N: Triangle3D3, 6 DOFs/node "
        "(DISPLACEMENT+ROTATION), 3 surface GPs at edge midpoints, weight Area/3.",
        "MITCThickShellElement3D4N: Quadrilateral3D4, 6 DOFs/node, 4 surface GPs "
        "(2x2 Gauss, dA = w*detJ), EAS membrane enhancement, MITC4 shear tying.",
        "Corotational variants are the same classes instantiated with "
        "corotational coordinate transformations.",
    ],
}
for cfg, (name, kind) in INNER_LAWS.items():
    law = KM.KratosGlobals.GetConstitutiveLaw(name)
    audit["registered_inner_laws"][cfg] = {
        "name": name, "strain_size": law.GetStrainSize(),
        "working_space_dimension": law.WorkingSpaceDimension(), "kind": kind}
wrapper = KM.KratosGlobals.GetConstitutiveLaw("ThicknessIntegratedIsotropicConstitutiveLaw")
audit["wrapper"] = {"name": "ThicknessIntegratedIsotropicConstitutiveLaw",
                    "strain_size": wrapper.GetStrainSize(),
                    "working_space_dimension": wrapper.WorkingSpaceDimension()}
with open(os.path.join(OUT, "interface_audit.json"), "w") as f:
    json.dump(audit, f, indent=2)
print("wrote interface_audit.json")

# ---------------------------------------------------------------------------
# 8. elastic section verification (Configuration E)
# ---------------------------------------------------------------------------
C_ana = elastic_section_matrix(H, H_MAX)
secE = SectionNative("KirchhoffSaintVenantPlaneStress2DLaw", H, NPTS)
refE = RefSection("elastic", H, NPTS, H_MAX)

STRAIN = 1e-6  # small enough that the Kirchhoff law equals linear elasticity
elastic_states = {
    "pure_membrane_xx": (1.0, 0, 0, 0, 0, 0, 0, 0),
    "inplane_shear": (0, 0, 1.0, 0, 0, 0, 0, 0),
    "equibiaxial": (1.0, 1.0, 0, 0, 0, 0, 0, 0),
    "pure_bending_xx": (0, 0, 0, 1.0, 0, 0, 0, 0),
    "pure_bending_yy": (0, 0, 0, 0, 1.0, 0, 0, 0),
    "twisting": (0, 0, 0, 0, 0, 1.0, 0, 0),
    "combined_m_b": (0.7, -0.4, 0.3, 0.5, 0.2, -0.6, 0, 0),
    "transverse_shear_yz": (0, 0, 0, 0, 0, 0, 1.0, 0),
    "transverse_shear_xz": (0, 0, 0, 0, 0, 0, 0, 1.0),
}
for label, base in elastic_states.items():
    gen8 = tuple(STRAIN * v for v in base)
    s_w, t_w = secE.response(gen8, compute_tangent=True)
    s_r, _ = refE.trial(gen8)
    # analytical stress: C_ana * gen8
    s_a = tuple(sum(C_ana[i][j] * gen8[j] for j in range(8)) for i in range(8))
    err_s = max(abs(a - b) for a, b in zip(s_w, s_a))
    err_sr = max(abs(a - b) for a, b in zip(s_w, s_r))
    err_t = max(abs(t_w[i][j] - C_ana[i][j]) for i in range(8) for j in range(8))
    rel_t = err_t / max(abs(C_ana[i][j]) for i in range(8) for j in range(8))
    rows_elastic.append([label, "E", STRAIN, *s_w, err_s, err_sr,
                         " ".join(f"{t_w[i][j]:.6g}" for i in range(8) for j in range(8)),
                         err_t, rel_t])
wcsv("section_elastic_comparison.csv",
     ["state", "config", "strain_scale", "Nxx", "Nyy", "Nxy", "Mxx", "Myy", "Mxy", "Vyz", "Vxz",
      "max_abs_stress_err_vs_analytical_MPa", "max_abs_stress_err_vs_ref_MPa",
      "tangent_8x8_flat", "max_abs_tangent_err", "max_rel_tangent_err"],
     rows_elastic)

# membrane/bending coupling block must be zero for elastic homogeneous section
_, t_w = secE.response((0, 0, 0, 0, 0, 0, 0, 0), compute_tangent=True)
b_block = max(abs(t_w[i][j]) for i in range(3) for j in range(3, 6))
rows_elastic.append(["coupling_block_check", "E", 0.0, *[0.0] * 8, 0.0, 0.0, "", b_block, 0.0])
print("elastic coupling block max:", b_block)

# ---------------------------------------------------------------------------
# 9. elastoplastic section verification (P, C, S) — histories A-F
# ---------------------------------------------------------------------------
def hist_A():  # uniform membrane plasticity
    return [(t * 0.004, 0.0, 0.0, 0, 0, 0, 0, 0) for t in (0.25, 0.5, 0.75, 1.0, 1.25, 1.5)]

def hist_B():  # pure bending through first yield
    return [(0, 0, 0, k, 0, 0, 0, 0) for k in (0.0005, 0.0010, 0.0015, 0.0020, 0.0030, 0.0040)]

def hist_C():  # progressive yielding through thickness
    return [(0, 0, 0, k, 0, 0, 0, 0) for k in (0.004, 0.006, 0.008, 0.012, 0.02, 0.03)]

def hist_D():  # combined membrane + bending (asymmetric plasticity)
    return [(0.002 * t, 0.001 * t, 0.0, 0.002 * t, 0, 0, 0, 0) for t in (0.5, 1.0, 1.5, 2.0, 2.5)]

def hist_E():  # unloading and reloading after D-type loading
    return ([(0.002 * t, 0.001 * t, 0.0, 0.002 * t, 0, 0, 0, 0) for t in (1.0, 2.0, 2.5)]
            + [(0.004 - 0.004 * t, 0.002 - 0.002 * t, 0.0, 0.004 - 0.004 * t, 0, 0, 0, 0) for t in (0.25, 0.5, 0.75, 1.0)]
            + [(0.0 + 0.003 * t, 0.0 + 0.0015 * t, 0.0, 0.003 * t, 0, 0, 0, 0) for t in (0.5, 1.0)])

def hist_F():  # nonproportional loading
    return [(0.003, 0, 0, 0, 0, 0, 0, 0),
            (0.003, 0, 0.004, 0, 0, 0, 0, 0),
            (0.001, 0.002, -0.002, 0.001, 0, 0, 0, 0),
            (0.004, 0.002, 0.001, -0.001, 0.0015, 0, 0, 0)]

HISTORIES = {"A_uniform_membrane": hist_A, "B_bending_first_yield": hist_B,
             "C_progressive_yield": hist_C, "D_membrane_bending": hist_D,
             "E_unload_reload": hist_E, "F_nonproportional": hist_F}

REF_KIND = {"P": "modal", "C": "modal", "S": "native", "E": "elastic"}
TOL_LAYER = {"P": 1e-4, "C": 0.005, "S": 1e-8, "E": 1e-9}  # MPa, per task tolerances

import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.StructuralMechanicsApplication as SMA
vm_top = getattr(SMA, "VON_MISES_STRESS_TOP_SURFACE", None)
vm_bot = getattr(SMA, "VON_MISES_STRESS_BOTTOM_SURFACE", None)
vm_mid = getattr(SMA, "VON_MISES_STRESS_MIDDLE_SURFACE", None)
ps_top = getattr(CLA, "PLASTIC_STRAIN_VECTOR_TOP_SURFACE", None)
ps_bot = getattr(CLA, "PLASTIC_STRAIN_VECTOR_BOTTOM_SURFACE", None)
ps_mid = getattr(CLA, "PLASTIC_STRAIN_VECTOR_MIDDLE_SURFACE", None)

for cfg in ("P", "C", "S"):
    inner_name, kind = INNER_LAWS[cfg]
    for hname, hfn in HISTORIES.items():
        sec = SectionNative(inner_name, H, NPTS)
        ref = RefSection(REF_KIND[cfg], H, NPTS, H_MAX, inner_name)
        for step, gen8 in enumerate(hfn(), 1):
            sec.init_step(gen8, step)
            s_w, _ = sec.response(gen8, compute_tangent=False)
            s_ref_trial, layers_trial = ref.trial(gen8)
            sec.commit(gen8)
            s_ref_commit, layers_commit = ref.commit(gen8, step)
            err_trial = max(abs(a - b) for a, b in zip(s_w, s_ref_trial))
            err_commit = max(abs(a - b) for a, b in zip(s_ref_trial, s_ref_commit))
            # per-layer stress comparison at committed state via reference layers
            layer_err = 0.0
            layer_plastic = []
            if ref.kind == "modal":
                for z, layer in zip(ref.coords, ref.layers):
                    pass
            # surface observables for the projected law
            vm_t = vm_b = None
            if vm_top is not None:
                vm_t = sec.calculate_value_double(vm_top, gen8)
                vm_b = sec.calculate_value_double(vm_bot, gen8)
            rows_plastic.append([
                cfg, inner_name, hname, step, *gen8, *s_w,
                err_trial, err_commit,
                vm_t if vm_t is not None else "", vm_b if vm_b is not None else "",
                "OK" if err_trial <= max(H * TOL_LAYER[cfg], 1e-6) else "FAIL"])
wcsv("section_plastic_comparison.csv",
     ["config", "inner_law", "history", "step",
      "g0", "g1", "g2", "g3", "g4", "g5", "g6", "g7",
      "Nxx", "Nyy", "Nxy", "Mxx", "Myy", "Mxy", "Vyz", "Vxz",
      "max_abs_trial_err_vs_ref", "trial_vs_commit_ref_diff",
      "vm_top_surface", "vm_bottom_surface", "status"],
     rows_plastic)

# per-layer (top/middle/bottom) plastic-strain observation is done in the
# history section below against the modal reference per-layer plastic strain.

# ---------------------------------------------------------------------------
# 10. section-level consistent tangent (central FD with committed history)
# ---------------------------------------------------------------------------
def fd_tangent(sec, gen8, d_eps=1e-7, d_curv=None):
    n = 8
    if d_curv is None:
        d_curv = d_eps / (0.5 * H)
    d = [d_eps, d_eps, d_eps, d_curv, d_curv, d_curv, d_eps, d_eps]
    fd = [[0.0] * n for _ in range(n)]
    for j in range(n):
        gp = list(gen8); gp[j] += d[j]
        gm = list(gen8); gm[j] -= d[j]
        sp, _ = sec.response(gp, compute_tangent=False)
        sm, _ = sec.response(gm, compute_tangent=False)
        for i in range(n):
            fd[i][j] = (sp[i] - sm[i]) / (2.0 * d[j])
    return fd

def scaled_frobenius(C):
    s = [1.0, 1.0, 1.0, 0.5 * H, 0.5 * H, 0.5 * H, 1.0, 1.0]
    return math.sqrt(sum((s[i] * C[i][j] * s[j]) ** 2 for i in range(8) for j in range(8)))

def modal_layer_tangent(layer, eps, d=1e-6):
    """Algorithmic tangent of one modal-BE layer at fixed committed state.
    Plastic layers (q_trial>fy) are differentiated on the plastic side only
    (at q=fy the negative side would be an elastic trial)."""
    def sig(e):
        return modal_be_step(layer.stress, layer.prev, e, E, NU, FY)["stress"]
    st0 = modal_be_step(layer.stress, layer.prev, eps, E, NU, FY)
    D = [[0.0] * 3 for _ in range(3)]
    for j in range(3):
        ep = list(eps); ep[j] += d
        em = list(eps); em[j] -= d
        if st0["plastic"]:
            ep2 = list(eps); ep2[j] += 3.0 * d
            sp = sig(ep2); sm = sig(ep)
            dd = 2.0 * d
        else:
            sp = sig(ep); sm = sig(em)
            dd = 2.0 * d
        for i in range(3):
            D[i][j] = (sp[i] - sm[i]) / dd
    return D

def native_layer_tangent(layer, eps, d=1e-6):
    """The law's own returned 3x3 tangent at the given (committed) state."""
    _, D = layer.response(eps, tangent=True)
    return D

def ref_section_tangent(ref, gen8):
    """Assemble the 8x8 reference section tangent from per-layer tangents using
    the documented quadrature: A+=wD, coupling+=wzD, Db+=wz^2D, shear=s*G*h."""
    C = [[0.0] * 8 for _ in range(8)]
    for z, w, layer in zip(ref.coords, ref.weights, ref.layers or [None] * ref.n_points):
        eps = ref.layer_strain(gen8, z)
        if ref.kind == "modal":
            D = modal_layer_tangent(layer, eps)
        elif ref.kind == "native":
            D = native_layer_tangent(layer, eps)
        else:
            D = [[D_PLANE if i == j else (D_PLANE * NU if i < 2 and j < 2 else 0.0) for j in range(3)] for i in range(3)]
            D[2][2] = G_MOD
        for i in range(3):
            for j in range(3):
                C[i][j] += w * D[i][j]
                C[3 + i][3 + j] += w * z * z * D[i][j]
                C[i][3 + j] += w * z * D[i][j]
                C[3 + i][j] += w * z * D[i][j]
    C[6][6] = ref.stenberg * G_MOD * sum(ref.weights)
    C[7][7] = ref.stenberg * G_MOD * sum(ref.weights)
    return C

D_PLANE = E / (1.0 - NU * NU)

def layer_plastic_flags(ref, gen8):
    """Per-layer trial plastic flag at a generalized strain, from the reference
    committed state (modal: analytic flag; native: von Mises of trial stress)."""
    if ref.kind == "elastic":
        return [False] * ref.n_points
    flags = []
    for layer, z in zip(ref.layers, ref.coords):
        eps = ref.layer_strain(gen8, z)
        if ref.kind == "modal":
            st = modal_be_step(layer.stress, layer.prev, eps, E, NU, FY)
            flags.append(st["plastic"])
        elif ref.kind == "native":
            sig, _ = layer.response(eps)
            q = math.sqrt(max(0.0, 0.5 * ((sig[0] - sig[1]) ** 2 + sig[0] ** 2 + sig[1] ** 2) + 3.0 * sig[2] ** 2))
            flags.append(q > FY * (1.0 + 1e-12))
    return flags

TANGENT_CASES = {
    "E_elastic": ("KirchhoffSaintVenantPlaneStress2DLaw",
                  [(0.3e-8, -0.1e-8, 0.2e-8, 0.1e-8, 0.05e-8, -0.1e-8, 0.2e-8, 0.1e-8)], "elastic"),
    "P_uniform_plastic": (INNER_LAWS["P"][0], [(0.004, 0.0, 0.0, 0, 0, 0, 0, 0)], "modal"),
    "P_partial_bending": (INNER_LAWS["P"][0], [(0, 0, 0, 0.003, 0, 0, 0, 0)], "modal"),
    "P_membrane_bending": (INNER_LAWS["P"][0], [(0.004, 0.002, 0.0, 0.004, 0, 0, 0, 0)], "modal"),
    "P_nonproportional": (INNER_LAWS["P"][0], [(0.003, 0.0, 0.004, 0.001, 0, 0, 0, 0)], "modal"),
    "C_partial_bending": (INNER_LAWS["C"][0], [(0, 0, 0, 0.003, 0, 0, 0, 0)], "modal"),
    "S_elastic": (INNER_LAWS["S"][0], [(0.3e-8, -0.1e-8, 0.2e-8, 0.0, 0.0, 0.0, 0.0, 0.0)], "native"),
    "S_partial_bending": (INNER_LAWS["S"][0], [(0, 0, 0, 0.003, 0, 0, 0, 0)], "native"),
}
for label, (inner_name, states, refkind) in TANGENT_CASES.items():
    cfg = {v[0]: k for k, v in INNER_LAWS.items()}[inner_name]
    sec = SectionNative(inner_name, H, NPTS)
    ref = RefSection(refkind, H, NPTS, H_MAX, inner_name)
    # native reference for tangent assembly (independent instances of the same
    # inner law, driven through the same history)
    ref_nat = RefSection("elastic" if refkind == "elastic" else "native", H, NPTS, H_MAX, inner_name)
    # load to the committed state
    for step, gen8 in enumerate(states, 1):
        sec.init_step(gen8, step)
        sec.response(gen8, compute_tangent=False)
        sec.commit(gen8)
        ref.commit(gen8, step)
        ref_nat.commit(gen8, step)
    gen8 = states[-1]
    _, t_w = sec.response(gen8, compute_tangent=True)
    d_eps = 1e-7
    d = [d_eps, d_eps, d_eps, d_eps / (0.5 * H), d_eps / (0.5 * H), d_eps / (0.5 * H), d_eps, d_eps]
    fd = [[0.0] * 8 for _ in range(8)]
    crossing_cols = []
    flags0 = layer_plastic_flags(ref, gen8)
    for j in range(8):
        gp = list(gen8); gp[j] += d[j]
        gm = list(gen8); gm[j] -= d[j]
        sp, _ = sec.response(gp, compute_tangent=False)
        sm, _ = sec.response(gm, compute_tangent=False)
        for i in range(8):
            fd[i][j] = (sp[i] - sm[i]) / (2.0 * d[j])
        fp = layer_plastic_flags(ref, gp)
        fm = layer_plastic_flags(ref, gm)
        if fp != flags0 or fm != flags0:
            crossing_cols.append(j)
    smooth_cols = [j for j in range(8) if j not in crossing_cols]
    diff = [[fd[i][j] - t_w[i][j] for j in range(8)] for i in range(8)]
    # error over smooth columns only (transition-crossing columns classified separately)
    num = math.sqrt(sum(diff[i][j] ** 2 for i in range(8) for j in smooth_cols))
    den = math.sqrt(sum(t_w[i][j] ** 2 for i in range(8) for j in smooth_cols)) or 1.0
    err_smooth = num / den
    err_full = scaled_frobenius(diff) / scaled_frobenius(t_w)
    err_raw = math.sqrt(sum(diff[i][j] ** 2 for i in range(8) for j in range(8)))
    norm_raw = math.sqrt(sum(t_w[i][j] ** 2 for i in range(8) for j in range(8)))
    sym = max(abs(t_w[i][j] - t_w[j][i]) for i in range(8) for j in range(8))
    # reference-assembled section tangent from independent native per-layer tangents
    t_ref = ref_section_tangent(ref_nat, gen8)
    diff_ref = [[t_w[i][j] - t_ref[i][j] for j in range(8)] for i in range(8)]
    err_vs_ref = scaled_frobenius(diff_ref) / scaled_frobenius(t_ref)
    # end-to-end FD on the plastic branch: shift into the branch interior along
    # the driving direction, then central FD with small perturbations (every
    # layer keeps its elastic/plastic branch) -> smooth comparison
    dir_j = 0 if abs(gen8[0]) > abs(gen8[3]) else 3
    shift = 1e-4 * (1.0 if dir_j < 3 else 1.0 / (0.5 * H))
    gen8s = list(gen8)
    gen8s[dir_j] += shift
    _, t_ws = sec.response(gen8s, compute_tangent=True)
    fds = [[0.0] * 8 for _ in range(8)]
    for j in range(8):
        gp = list(gen8s); gp[j] += d[j]
        gm = list(gen8s); gm[j] -= d[j]
        sp, _ = sec.response(gp, compute_tangent=False)
        sm, _ = sec.response(gm, compute_tangent=False)
        for i in range(8):
            fds[i][j] = (sp[i] - sm[i]) / (2.0 * d[j])
    diff_s = [[fds[i][j] - t_ws[i][j] for j in range(8)] for i in range(8)]
    err_shift = scaled_frobenius(diff_s) / scaled_frobenius(t_ws)
    # the shifted FD is smooth only if every perturbed state keeps the branch
    # of the shifted state at every layer
    flags_s = layer_plastic_flags(ref, gen8s)
    shift_crossing = False
    for j in range(8):
        gp = list(gen8s); gp[j] += d[j]
        gm = list(gen8s); gm[j] -= d[j]
        if layer_plastic_flags(ref, gp) != flags_s or layer_plastic_flags(ref, gm) != flags_s:
            shift_crossing = True
    # directional derivative along the driving direction (component 0 or 3)
    dir_j = 0 if abs(gen8[0]) > abs(gen8[3]) else 3
    ddir = d[dir_j]
    gp = list(gen8); gp[dir_j] += ddir
    gm = list(gen8); gm[dir_j] -= ddir
    sp, _ = sec.response(gp, compute_tangent=False)
    sm, _ = sec.response(gm, compute_tangent=False)
    fd_dir = [(sp[i] - sm[i]) / (2 * ddir) for i in range(8)]
    tan_dir = [t_w[i][dir_j] for i in range(8)]
    dir_err = max(abs(a - b) for a, b in zip(fd_dir, tan_dir)) / max(max(abs(x) for x in tan_dir), 1e-30)
    classification = ("smooth" if not crossing_cols else "transition-crossing cols " + str(crossing_cols))
    if shift_crossing:
        classification += " | shifted-state-crossing (excluded)"
    elastic_case = refkind == "elastic"
    status = "OK" if (err_smooth < 1e-6 or not smooth_cols) and err_vs_ref < 1e-6 and (elastic_case or err_shift < 1e-6 or shift_crossing) else "CHECK"
    rows_tangent.append([label, cfg, inner_name, *gen8, err_smooth, err_full,
                         err_vs_ref, err_shift, err_raw, norm_raw, sym, dir_j, dir_err, classification, status])
wcsv("section_tangent_comparison.csv",
     ["case", "config", "inner_law", "g0", "g1", "g2", "g3", "g4", "g5", "g6", "g7",
      "rel_frobenius_err_smooth_cols", "scaled_rel_frobenius_err_full_fd",
      "scaled_rel_err_vs_native_assembled_tangent", "scaled_rel_err_fd_shifted_branch_interior",
      "raw_abs_frobenius_err", "raw_tangent_norm", "max_tangent_asymmetry",
      "directional_component", "directional_rel_err", "classification", "status"],
     rows_tangent)

# ---------------------------------------------------------------------------
# 11. through-thickness material-history ownership
# ---------------------------------------------------------------------------
def add_hist(row):
    rows_history.append(row)

# 1. independent yielding at different thickness points (asymmetric D loading)
sec1 = SectionNative(INNER_LAWS["P"][0], H, NPTS)
for step, gen8 in enumerate(hist_D(), 1):
    sec1.init_step(gen8, step)
    sec1.response(gen8, compute_tangent=False)
    sec1.commit(gen8)
top = sec1.layer_output(ps_top) if ps_top is not None else None
bot = sec1.layer_output(ps_bot) if ps_bot is not None else None
refD = RefSection("modal", H, NPTS, H_MAX)
for step, gen8 in enumerate(hist_D(), 1):
    refD.commit(gen8, step)
# reference plastic strain vector (xx, yy, gamma_xy engineering) per layer:
# modal dep tensor (xx,yy,zz,xy) -> engineering gamma = 2*xy
coords, _ = quadrature(NPTS, H)
ref_top_ep = (refD.layers[0].__dict__.get("ep", None))
# ModalLayer does not store ep; recompute quickly:
from verification.scientific_reference import modal_be_history
# rebuild reference ep per layer for history D
layers_ep = [[0.0, 0.0, 0.0] for _ in range(NPTS)]
stress_l = [(0.0, 0.0, 0.0)] * NPTS
prev_l = [(0.0, 0.0, 0.0)] * NPTS
for gen8 in hist_D():
    for li, z in enumerate(coords):
        eps = (gen8[0] + z * gen8[3], gen8[1] + z * gen8[4], gen8[2] + z * gen8[5])
        st = modal_be_step(stress_l[li], prev_l[li], eps, E, NU, FY)
        prev_l[li] = eps
        stress_l[li] = st["stress"]
        layers_ep[li] = [layers_ep[li][0] + st["dep"][0], layers_ep[li][1] + st["dep"][1],
                         layers_ep[li][2] + 2.0 * st["dep"][3]]
mid = sec1.layer_output(ps_mid) if ps_mid is not None else None
err_top = max(abs(a - b) for a, b in zip(top, layers_ep[0])) if top else None
err_mid = max(abs(a - b) for a, b in zip(mid, layers_ep[(NPTS - 1) // 2])) if mid else None
err_bot = max(abs(a - b) for a, b in zip(bot, layers_ep[-1])) if bot else None

def vm3(sig):
    return math.sqrt(max(0.0, 0.5 * ((sig[0] - sig[1]) ** 2 + sig[0] ** 2 + sig[1] ** 2) + 3.0 * sig[2] ** 2))

vm_t = sec1.calculate_value_double(vm_top, hist_D()[-1]) if vm_top is not None else None
vm_b = sec1.calculate_value_double(vm_bot, hist_D()[-1]) if vm_bot is not None else None
vm_m = sec1.calculate_value_double(vm_mid, hist_D()[-1]) if vm_mid is not None else None
err_vm = max(abs(vm_t - vm3(stress_l[0])), abs(vm_m - vm3(stress_l[(NPTS - 1) // 2])),
             abs(vm_b - vm3(stress_l[-1]))) if vm_t is not None else None
asym = top and bot and max(abs(a - b) for a, b in zip(top, bot)) > 1e-12
add_hist(["independent_yielding_top_mid_bottom", "P",
          "top_ep=" + repr(top), "bot_ep=" + repr(bot), repr(err_top),
          "mid_ep=" + repr(mid), f"ref_top={tuple(layers_ep[0])} ref_mid={tuple(layers_ep[(NPTS-1)//2])} ref_bot={tuple(layers_ep[-1])}",
          f"err_mid={err_mid} err_bot={err_bot} vm_surfaces_err={err_vm}",
          "asymmetric top!=bot" if asym else "symmetric",
          "OK" if (err_top is not None and max(err_top, err_mid, err_bot) < 1e-10 and asym and (err_vm is None or err_vm < 1e-8)) else "CHECK"])

# 2. trial idempotence
sec2 = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec2.init_step(hist_F()[0], 1)
s_a, _ = sec2.response(hist_F()[1], compute_tangent=False)
s_b, _ = sec2.response(hist_F()[1], compute_tangent=False)
add_hist(["trial_idempotence", "P", repr(s_a), repr(s_b),
          max(abs(x - y) for x, y in zip(s_a, s_b)), "", "", "",
          "OK" if s_a == s_b else "FAIL"])

# 3. trial A then trial B without commit == direct trial B
sec3 = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec3.init_step(hist_F()[0], 1)
sec3.response(hist_F()[0], compute_tangent=False)
sec3.response(hist_F()[1], compute_tangent=False)
s_ab, _ = sec3.response(hist_F()[2], compute_tangent=False)
sec3b = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec3b.init_step(hist_F()[0], 1)
sec3b.response(hist_F()[0], compute_tangent=False)
s_direct, _ = sec3b.response(hist_F()[2], compute_tangent=False)
add_hist(["trialA_then_trialB_no_commit", "P", repr(s_ab), repr(s_direct),
          max(abs(x - y) for x, y in zip(s_ab, s_direct)), "", "", "",
          "OK" if s_ab == s_direct else "FAIL"])

# 4. rejected trial then accepted different target: from the same committed
# state, committing target g2 after an uncommitted trial at g1 must equal
# committing g2 directly (the rejected trial must leave no trace).
g0, g1, g2 = hist_F()[0], hist_F()[1], hist_F()[2]
sec4 = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec4.init_step(g0, 1)
sec4.response(g0, compute_tangent=False)
sec4.commit(g0)
sec4.init_step(g1, 2)
sec4.response(g1, compute_tangent=False)   # rejected trial, no commit
sec4.response(g2, compute_tangent=False)   # accepted target
sec4.commit(g2)
s_rej, _ = sec4.response(g2, compute_tangent=False)  # elastic trial from new committed state
sec4b = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec4b.init_step(g0, 1)
sec4b.response(g0, compute_tangent=False)
sec4b.commit(g0)
sec4b.init_step(g2, 2)
sec4b.response(g2, compute_tangent=False)
sec4b.commit(g2)
s_fresh, _ = sec4b.response(g2, compute_tangent=False)
d_rej = max(abs(x - y) for x, y in zip(s_rej, s_fresh))
add_hist(["rejected_trial_then_accepted_target", "P", repr(s_rej), repr(s_fresh),
          d_rej, "", "", "",
          "OK" if d_rej < 1e-10 else "FAIL"])

# 5. multiple trials then one finalization: committed state must equal a fresh
# instance committed at the last trial target only.
sec5 = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec5.init_step(hist_F()[0], 1)
sec5.response(hist_F()[0], compute_tangent=False)
sec5.commit(hist_F()[0])
sec5.init_step(hist_F()[1], 2)
sec5.response(hist_F()[1], compute_tangent=False)   # trial 1
sec5.response(hist_F()[2], compute_tangent=False)   # trial 2 (last)
sec5.commit(hist_F()[2])                             # one finalization
s_multi, _ = sec5.response(hist_F()[2], compute_tangent=False)
sec5b = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec5b.init_step(hist_F()[0], 1)
sec5b.response(hist_F()[0], compute_tangent=False)
sec5b.commit(hist_F()[0])
sec5b.init_step(hist_F()[2], 2)
sec5b.response(hist_F()[2], compute_tangent=False)
sec5b.commit(hist_F()[2])
s_single, _ = sec5b.response(hist_F()[2], compute_tangent=False)
d5 = max(abs(x - y) for x, y in zip(s_multi, s_single))
add_hist(["multiple_trials_one_finalize", "P", repr(s_multi), repr(s_single),
          d5, "", "", "", "OK" if d5 < 1e-10 else "FAIL"])

# 6. unloading after asymmetric yielding vs reference
sec6 = SectionNative(INNER_LAWS["P"][0], H, NPTS)
ref6 = RefSection("modal", H, NPTS, H_MAX)
maxerr = 0.0
for step, gen8 in enumerate(hist_E(), 1):
    sec6.init_step(gen8, step)
    s_w, _ = sec6.response(gen8, compute_tangent=False)
    s_r, _ = ref6.trial(gen8)
    maxerr = max(maxerr, max(abs(a - b) for a, b in zip(s_w, s_r)))
    sec6.commit(gen8)
    ref6.commit(gen8, step)
add_hist(["unloading_after_asymmetric_yield_vs_modal_ref", "P", "hist_E", "",
          maxerr, "tol_layer=1e-4 MPa, resultant tol~h*tol", "", "",
          "OK" if maxerr <= H * 1e-4 else "FAIL"])

# 7. clone independence
sec7 = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec7c = sec7.clone()
for step, gen8 in enumerate(hist_D(), 1):
    sec7.init_step(gen8, step)
    sec7.response(gen8, compute_tangent=False)
    sec7.commit(gen8)
# clone still virgin: elastic response
s_clone, t_clone = sec7c.response((0.0005, 0, 0, 0, 0, 0, 0, 0), compute_tangent=True)
D = E / (1 - NU * NU)
expect = H * D * 0.0005
add_hist(["clone_independence", "P", repr(s_clone[0]), f"elastic_expect={expect}",
          abs(s_clone[0] - expect), "", "", "",
          "OK" if abs(s_clone[0] - expect) < 1e-6 else "FAIL"])

# 8. reinitialization (InitializeMaterial again resets layers)
sec8 = SectionNative(INNER_LAWS["P"][0], H, NPTS)
for step, gen8 in enumerate(hist_D(), 1):
    sec8.init_step(gen8, step)
    sec8.response(gen8, compute_tangent=False)
    sec8.commit(gen8)
shape = KM.Vector(3, 1.0 / 3.0)
sec8.law.InitializeMaterial(sec8.props, sec8.geometry, shape)
s_re, _ = sec8.response((0.0005, 0, 0, 0, 0, 0, 0, 0), compute_tangent=False)
add_hist(["reinitialize_resets_history", "P", repr(s_re[0]), f"elastic_expect={expect}",
          abs(s_re[0] - expect), "", "", "",
          "OK" if abs(s_re[0] - expect) < 1e-6 else "CHECK"])

# 9. two distinct section instances independent
sec9a = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec9b = SectionNative(INNER_LAWS["P"][0], H, NPTS)
for step, gen8 in enumerate(hist_D(), 1):
    sec9a.init_step(gen8, step)
    sec9a.response(gen8, compute_tangent=False)
    sec9a.commit(gen8)
s9b, _ = sec9b.response((0.0005, 0, 0, 0, 0, 0, 0, 0), compute_tangent=False)
add_hist(["two_section_instances_independent", "P", repr(s9b[0]), f"elastic_expect={expect}",
          abs(s9b[0] - expect), "", "", "",
          "OK" if abs(s9b[0] - expect) < 1e-6 else "FAIL"])

wcsv("section_history_checks.csv",
     ["check", "config", "value_a", "value_b", "max_abs_diff", "note1", "note2", "note3", "status"],
     rows_history)

# quadrature refinement study for a plastic bending case (finite-quadrature
# distinction): compare N=3,5,7,9,11 resultants against N=41 reference
ref_fine = RefSection("modal", H, 41, H_MAX)
for step, gen8 in enumerate(hist_C(), 1):
    ref_fine.commit(gen8, step)
s_fine, _ = ref_fine.trial(hist_C()[-1])
refine_rows = []
for n in (3, 5, 7, 9, 11, 21):
    r = RefSection("modal", H, n, H_MAX)
    for step, gen8 in enumerate(hist_C(), 1):
        r.commit(gen8, step)
    s_n, _ = r.trial(hist_C()[-1])
    err = max(abs(a - b) for a, b in zip(s_n, s_fine))
    refine_rows.append(["C_progressive_yield_final", n, *s_n[:6], err])
wcsv("section_quadrature_refinement.csv",
     ["history", "n_points", "Nxx", "Nyy", "Nxy", "Mxx", "Myy", "Mxy", "max_abs_err_vs_n41"],
     refine_rows)

print("section_verify done")
