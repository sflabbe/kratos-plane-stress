"""Verify section ownership in actual elements and shared Properties."""
import sys
from pathlib import Path

import numpy as np

from kratos_section import G_MOD, RefSection, SectionNative
from section import FY, H, PROJECTED, layers, state, write_rows
from shell import Fixture, L, NPTS, W, Z, observations, section_history, trace_module


def section_pair():
    a = SectionNative(PROJECTED)
    b = a.clone()
    assert a.props is b.props
    refs = [RefSection("modal"), RefSection("modal")]
    history = [(state(.0026, -.0003, .0003, .0011), state(.0003)),
               (state(.0017, .0017, .0029, .0012, .0005), state(.0004, .0001)),
               (state(.00145, .00145, .0026, .0011, .00046), state(.00145, .00145, .0026, .0011, .00046))]
    rows = []
    for step, pair in enumerate(history, 1):
        for participant, (sec, ref, q) in enumerate(zip((a, b), refs, pair), 1):
            expected, _ = ref.trial(q)
            sec.init_step(q, step)
            actual, _ = sec.response(q)
            row = compare_resultants(actual, expected)
            rows.append(dict(scope="section", family="wrapper", step=step, participant=participant, gp=0,
                             branches="".join("P" if x["plastic"] else "E" for x in layers(ref, q)),
                             q=q.tolist(), actual=actual, reference=expected, **row))
            sec.commit(q)
            ref.commit(q)
    assert rows[-1]["branches"] != rows[-2]["branches"]
    assert np.linalg.norm(np.subtract(rows[-1]["actual"], rows[-2]["actual"])) > H * FY / 10
    return rows


def compare_resultants(actual, expected):
    err = np.abs(np.subtract(actual, expected))
    limits = 1e-4 * np.array([sum(W)] * 3 + [W @ np.abs(Z)] * 3 + [sum(W)] * 2)
    assert max(err / limits) <= 1
    return dict(membrane_error_N_per_mm=max(err[:3]), bending_error_N_mm_per_mm=max(err[3:6]),
                shear_error_N_per_mm=max(err[6:]), max_error_over_tolerance=max(err / limits), status="PASS")


def compare_layer_path(ref, observed, gp, q, previous_ep, eps_ref=1e-12):
    steps = layers(ref, q)
    want_stress = [st["stress"] for st in steps]
    want_strain = [ref.layer_strain(q, z) for z in Z]
    ep = previous_ep + np.asarray([st["dep"] for st in steps])
    strain_error = np.max(np.abs(observed["strain"][gp] - want_strain))
    stress_error = np.max(np.abs(observed["stress"][gp] - want_stress))
    ep_error = np.max(np.abs(observed["plastic"][gp] - ep))
    assert strain_error < eps_ref, (strain_error, observed["strain"][gp], want_strain)
    assert stress_error <= 1e-4, (stress_error, observed["stress"][gp], want_stress)
    assert ep_error < eps_ref, (ep_error, observed["plastic"][gp], ep)
    resultants = np.r_[W @ observed["stress"][gp], (W * Z) @ observed["stress"][gp],
                      H * ref.stenberg * G_MOD * q[6:]]
    ref_resultants, _ = ref.trial(q)
    row = dict(strain_error=strain_error, stress_error_MPa=stress_error, stress_error_over_tolerance=stress_error/1e-4,
               plastic_strain_error=ep_error, alpha_max=max(observed["alpha"][gp]),
               evidence="direct accepted layer restart state and independent path",
               **compare_resultants(resultants, ref_resultants))
    branches = "".join("P" if st["plastic"] else "E" for st in steps)
    ref.commit(q)
    return ep, branches, resultants, row


def element_pair(native, family):
    fixture = Fixture(family, PROJECTED, False, count=2)
    n = 3 if family == "CSDSG3" else 4
    refs = [[RefSection("modal", H, NPTS, np.sqrt(2.) * L) for _ in range(n)] for _ in range(2)]
    ep = np.zeros((2, n, NPTS, 4))
    history = [(.0029, .00035), (.0038, .0006), (.0032, .0032), (.0035, .0035)]
    rows, fields = [], []
    for step, (ea, eb) in enumerate(history, 1):
        def field(X, element):
            ex = (ea, eb)[element]
            return np.array([ex * (X[0] - 2*L*element), 0., 0.]), np.zeros(3)
        fixture.step(step, field)
        text = native.snapshot(fixture.mp).decode("ascii")
        for j, ((q, _), actual) in enumerate(zip(observations(fixture, native, text), section_history(text, n, 2))):
            for gp in range(n):
                want_q = state(ex=(ea, eb)[j])
                assert np.max(np.abs(q[gp] - want_q)) < 1e-12
                want_r, _ = refs[j][gp].trial(want_q)
                ep[j, gp], branches, r, detail = compare_layer_path(refs[j][gp], actual, gp, want_q, ep[j, gp])
                rows.append(dict(scope="element", family=family, step=step, participant=j+1, gp=gp+1,
                                 branches=branches, q=q[gp].tolist(), actual=r.tolist(), reference=want_r,
                                 **{k: detail[k] for k in ("membrane_error_N_per_mm", "bending_error_N_mm_per_mm",
                                                          "shear_error_N_per_mm", "max_error_over_tolerance", "status")}))
                fields.append(dict(family=family, step=step, element=j+1, gp=gp+1, branches=branches, **detail))
    assert rows[0]["branches"] == "PPPPP" and rows[n]["branches"] == "EEEEE"
    assert abs(rows[4*n]["actual"][0] - rows[5*n]["actual"][0]) > 50.
    return rows, fields


def nonuniform_field(family, stage):
    def field(X, _):
        x, y = X[:2] / L
        if family == "CSDSG3":
            ex, drill = [(.00065, .003), (.0008, .0045), (.00065, 0), (.00085, 0)][stage]
            return np.array([L * ex * x, 0., 0.]), np.array([0., 0., drill * y])
        # Q4 bilinear rotation theta_y. Curvature kxx = scale*y/L
        # and twist kxy = scale*x/L. A symmetric through-thickness
        # history keeps membrane and EAS coupling near zero.
        scale = (.0015, .003, 0., .0003)[stage]
        return np.zeros(3), np.array([0., L * scale * x * y, 0.])
    return field


def surface_points(native, family):
    fixture = Fixture(family, PROJECTED, False)
    n = 3 if family == "CSDSG3" else 4
    refs = [RefSection("modal", H, NPTS, np.sqrt(2.) * L) for _ in range(n)]
    ep = np.zeros((n, NPTS, 4))
    rows = []
    for step in range(1, 5):
        fixture.step(step, nonuniform_field(family, step - 1))
        text = native.snapshot(fixture.mp).decode("ascii")
        q, _ = next(observations(fixture, native, text))
        actual = next(section_history(text, n, 1))
        for gp, (ref, strain) in enumerate(zip(refs, q)):
            ep[gp], branches, r, detail = compare_layer_path(ref, actual, gp, strain, ep[gp])
            rows.append(dict(family=family, step=step, gp=gp+1, q=strain.tolist(), branches=branches,
                             N_N_per_mm=r[:3].tolist(), M_N_mm_per_mm=r[3:6].tolist(), V_N_per_mm=r[6:].tolist(),
                             strains_by_layer=actual["strain"][gp].tolist(), stresses_MPa_by_layer=actual["stress"][gp].tolist(),
                             committed_plastic_tensor_by_layer=actual["plastic"][gp].tolist(),
                             **detail))
        if step == 1:
            assert np.max(np.ptp(q, axis=0)) > 1e-4
            assert len(set(row["branches"] for row in rows[-n:])) >= 2, (family, q, [r["branches"] for r in rows[-n:]])
        if step == 3:
            assert np.max(np.ptp(actual["stress"], axis=0)) > 10.
            assert np.max(np.ptp(actual["plastic"], axis=0)) > 1e-4
    return rows


def history_campaign(out, native):
    shared = section_pair()
    layers_shared, surface = [], []
    for family in ("CSDSG3", "MITC4"):
        rows, fields = element_pair(native, family)
        shared.extend(rows)
        layers_shared.extend(fields)
        surface.extend(surface_points(native, family))
    write_rows(out, "shared_properties_history_checks.csv", shared)
    write_rows(out, "shared_properties_layer_checks.csv", layers_shared)
    write_rows(out, "surface_gp_history_checks.csv", surface)
    print("shared Properties and surface integration point histories passed")


if __name__ == "__main__":
    history_campaign(Path(sys.argv[1]), trace_module(sys.argv[2]))
