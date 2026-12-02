"""Verification-only section integration with native points and a constrained 3D oracle."""

import math
from dataclasses import dataclass

import numpy as np

from scripts.task07a.qualify import (ALPHA, DISSIPATION, KM, TENSOR, NativePoint, S235,
                                     absmax, elastic_matrix, matrix, mises)
from kratos_section import INNER_LAWS, SectionNative
from tests.common import MaterialPoint
from verification.five_component_reference import (Constrained3D, History, ZZ,
                                                    tensor_to_mandel)
from .shear import COUNTS, E, FY, G, H, K_PHYS, NU, PROFILES, TY, eta, profile, simpson

LAYER_COUNT = 17
ELASTIC = elastic_matrix(E, NU)
COMPLIANCE = np.linalg.inv(ELASTIC)
SCALE = np.array([1., 1., 1., H, H, H, 1., 1.])
BASELINE_K = K_PHYS * eta(math.sqrt(2) / H) * G * H
STRESS_ENERGY = KM.KratosGlobals.GetVariable("STRAIN_ENERGY")
BLOCKS = dict(mm=(slice(3), slice(3)), mb=(slice(3), slice(3, 6)),
              ms=(slice(3), slice(6, 8)), bm=(slice(3, 6), slice(3)),
              bb=(slice(3, 6), slice(3, 6)), bs=(slice(3, 6), slice(6, 8)),
              sm=(slice(6, 8), slice(3)), sb=(slice(6, 8), slice(3, 6)),
              ss=(slice(6, 8), slice(6, 8)))


@dataclass
class Layer:
    stress: np.ndarray
    tangent: np.ndarray | None
    state: History
    ezz: float
    energy: float
    active: bool


class Section:
    def __init__(self, model, route, count=LAYER_COUNT, shear_scale=1.):
        xi, self.w = simpson(count)
        self.z = H * xi / 2
        self.f = profile(model, xi, shear_scale) if route != "baseline" else np.zeros(count)
        self.B = np.zeros((count, 5, 8))
        self.B[:, :3, :3] = np.eye(3)
        self.B[:, :3, 3:6] = self.z[:, None, None] * np.eye(3)
        self.B[:, 3:, 6:] = self.f[:, None, None] * np.eye(2)
        self.route = route
        self.state = [History.virgin() for _ in xi]
        self.oracle = Constrained3D(*S235) if route == "oracle" else None
        self.native = ([NativePoint() for _ in xi] if route == "native" else
                       [MaterialPoint("projected") for _ in xi] if route == "baseline" else [])
        self.stock = SectionNative(INNER_LAWS["P"][0], H, count) if route == "baseline" else None
        self.previous_target = np.zeros(8)
        self.previous_stress = np.zeros((count, 5))

    def predict_branch(self, target):
        def branch(strain, state):
            ep = state.plastic[[0, 1, 3, 4, 5]] * [1, 1, math.sqrt(2), math.sqrt(2), math.sqrt(2)]
            q = mises(ELASTIC @ (strain - ep))
            return q > FY * (1 + 1e-12), q / FY - 1
        flags, margins = zip(*(branch(strain, state) for strain, state in zip(self.B @ target, self.state)))
        return "".join("P" if active else "E" for active in flags), min(abs(x) for x in margins)

    def trial(self, target, *, tangent=True, diagnostics=True):
        layers = []
        for i, strain in enumerate(self.B @ target):
            if self.oracle:
                v = self.oracle.solve(strain, self.state[i], tangent=tangent)
                data = Layer(v.retained_stress, v.schur if tangent else None, v.history, v.strain[ZZ],
                             v.energy, v.delta_alpha > 1e-14)
            elif self.route == "native":
                point = self.native[i]
                stress, c = point.response(strain, tangent=tangent)
                state = point.history() if diagnostics else self.state[i]
                energy = point.value(STRESS_ENERGY) if diagnostics else 0
                data = Layer(stress, c, state, state.plastic[ZZ] - NU * sum(stress[:2]) / E,
                             energy, state.alpha - self.state[i].alpha > 1e-14)
            else:
                point = self.native[i]
                stress3, c3 = point.evaluate(strain[:3])
                stress = np.r_[stress3, 0., 0.]
                c = np.zeros((5, 5))
                c[:3, :3] = c3
                # The public three-component bindings expose these diagnostics after finalization.
                data = Layer(stress, c, self.state[i], 0., 0.5 * stress @ COMPLIANCE @ stress, False)
            layers.append(data)
        stress = np.array([layer.stress for layer in layers])
        s = np.einsum("l,lji,lj->i", self.w, self.B, stress)
        c = (np.einsum("l,lji,ljk,lkn->in", self.w, self.B, [layer.tangent for layer in layers], self.B)
             if tangent else None)
        if self.stock:
            s[6:] = BASELINE_K * target[6:]
            if tangent:
                c[6:, 6:] = np.eye(2) * BASELINE_K
        return s, c, layers

    def accept(self, target, layers):
        if self.stock:
            for i, (point, strain, layer) in enumerate(zip(self.native, self.B @ target, layers)):
                point.evaluate(strain[:3], commit=True)
                law = point.law
                state = History(tensor_to_mandel(matrix(law.GetValue(TENSOR), 3)),
                                law.GetValue(ALPHA), law.GetValue(DISSIPATION))
                layer.active = state.alpha - self.state[i].alpha > 1e-14
                layer.state = state
                layer.ezz = state.plastic[ZZ] - NU * sum(layer.stress[:2]) / E
            self.stock.commit(target)
        elif self.native:
            for point, strain, layer in zip(self.native, self.B @ target, layers):
                point.set_target(strain)
                point.accept()
                state = point.history(committed=True)
                assert np.array_equal(state.plastic, layer.state.plastic)
                assert state.alpha == layer.state.alpha and state.dissipation == layer.state.dissipation
        self.state = [layer.state for layer in layers]
        self.previous_target = target.copy()
        self.previous_stress = np.array([layer.stress for layer in layers])


def relative(actual, reference, floor=1e-3 * E * H):
    return np.linalg.norm(actual - reference) / max(np.linalg.norm(reference), floor)


def compare(sink, limits, sec, actual, reference, record=None):
    s, c, layers = actual
    r, a, oracle_layers = reference
    for z, left, right in zip(sec.z, layers, oracle_layers):
        sink.check("native_layer_stress", absmax(left.stress - right.stress), limits["layer_stress_MPa"])
        sink.check("native_layer_tangent", relative(left.tangent, right.tangent, 1e-3 * E),
                   limits["smooth_tangent_relative"])
        sink.check("native_layer_history", max(absmax(left.state.plastic - right.state.plastic),
                                              abs(left.state.alpha - right.state.alpha), abs(left.ezz - right.ezz)),
                   limits["layer_history_strain_absolute"])
        sink.check("native_layer_dissipation", abs(left.state.dissipation - right.state.dissipation),
                   limits["layer_dissipation_MPa_absolute"])
        assert left.active == right.active
        if record:
            sink.add("native_oracle_layer_comparison", **record, z=z, active=right.active,
                     oracle_stress=right.stress, oracle_tangent=right.tangent, oracle_plastic_mandel=right.state.plastic,
                     oracle_alpha=right.state.alpha, oracle_ezz=right.ezz, oracle_energy=right.energy,
                     oracle_dissipation=right.state.dissipation,
                     stress_error=absmax(left.stress - right.stress), ezz_error=abs(left.ezz - right.ezz))
    stress_tol = limits["layer_stress_MPa"]
    for name, slc, factor in (("N", slice(3), H), ("M", slice(3, 6), sec.w @ abs(sec.z)),
                              ("Q", slice(6, 8), sec.w @ abs(sec.f))):
        sink.check(f"native_resultant_{name}", absmax(s[slc] - r[slc]), stress_tol * factor)
    direct = sec.w @ np.array([v.stress[3:] - ref.stress[3:] for v, ref in zip(layers, oracle_layers)])
    sink.check("native_direct_Q", absmax(direct), H * stress_tol)
    for attr in ("energy", "dissipation"):
        values = ([v.energy - ref.energy for v, ref in zip(layers, oracle_layers)] if attr == "energy" else
                  [v.state.dissipation - ref.state.dissipation for v, ref in zip(layers, oracle_layers)])
        sink.check(f"native_{attr}", abs(sec.w @ values), limits[f"{attr}_N_per_mm_absolute"])
    sink.check("native_section_tangent", relative(c / np.outer(SCALE, SCALE), a / np.outer(SCALE, SCALE)),
               limits["smooth_tangent_relative"])
    if record:
        sink.add("native_oracle_section_comparison", **record, oracle_resultant=r, oracle_tangent=a,
                 oracle_direct_shear=sec.w @ np.array([v.stress[3:] for v in oracle_layers]),
                 oracle_energy=sec.w @ [v.energy for v in oracle_layers],
                 oracle_dissipation=sec.w @ [v.state.dissipation for v in oracle_layers],
                 membrane_error=absmax(s[:3] - r[:3]), bending_error=absmax(s[3:6] - r[3:6]),
                 shear_error=absmax(s[6:] - r[6:]), direct_shear_error=absmax(direct))


def state(*values):
    """Targets in scaled coordinates, with strain units of 1e-3."""
    return np.array([*values, *([0.] * (8 - len(values)))]) * 1e-3 / SCALE


ASYMMETRIC = state(1.7, -.1, .32, 3.2, -.5, .82, 2.2, -.8)
PRELOAD = state(2.6, -.3, .3, 2.2, 0., 0., 1.1, .5)
MIXED = {
    "elastic": ([], state(.33, -.16, .2, .5, 0., .1, .2, .3)),
    "membrane": ([state(1.8)], state(3.2, .35, .22)),
    "bending": ([state(0, 0, 0, 1.7)], state(0, 0, 0, 3.55, -.3, .6)),
    "pure_shear": ([], state(0, 0, 0, 0, 0, 0, 2.38)),
    "membrane_shear": ([state(.73, 0, 0, 0, 0, 0, 1.)], state(1.04, 0, .28, 0, 0, 0, 1.36, .44)),
    "bending_shear": ([state(0, 0, 0, 1.4, 0, 0, 1.0)], state(0, 0, 0, 2.8, .2, .5, 1.8, -.3)),
    "asymmetric": ([.60 * ASYMMETRIC], ASYMMETRIC),
    "nonproportional": ([PRELOAD], state(1.7, 1.7, 2.9, 2.4, 1., 2.2, -1.7, 1.3)),
    "unloading": ([.60 * ASYMMETRIC, ASYMMETRIC], .83 * ASYMMETRIC),
    "reversal": ([.60 * ASYMMETRIC, ASYMMETRIC, .83 * ASYMMETRIC], -1.15 * ASYMMETRIC),
    "reloading": ([.60 * ASYMMETRIC, ASYMMETRIC, .83 * ASYMMETRIC, -1.15 * ASYMMETRIC], 1.3 * ASYMMETRIC),
}


def tangent_checks(sink, limits, model, case, sec, oracle, target, actual, reference):
    base, margin = sec.predict_branch(target)
    scale = np.outer(SCALE, SCALE)
    c, ref = actual[1] / scale, reference[1] / scale
    eig = np.linalg.eigvalsh(c)
    norm = np.linalg.norm(c)
    sink.check("tangent_symmetry", np.linalg.norm(c - c.T) / norm, limits["symmetry_relative"])
    sink.check("tangent_psd", max(0., -eig[0]) / norm, limits["psd_relative"])
    sink.add("section_tangent_matrices", model=model, case=case, branches=base, scaled_tangent=c,
             oracle_scaled_tangent=ref, eigenvalues=eig, rank=int(sum(eig > norm * limits["rank_threshold_relative"])),
             **{f"norm_{block}": np.linalg.norm(c[slc]) for block, slc in BLOCKS.items()})
    for block, slc in BLOCKS.items():
        error = relative(c[slc], ref[slc])
        sink.check("oracle_block_" + block, error, limits["smooth_tangent_relative"])
        sink.add("section_tangent_comparison", model=model, case=case, derivative="oracle", component=block,
                 step="", native_error=error, oracle_error="", absolute_error=np.linalg.norm(c[slc] - ref[slc]))
    directions = list(np.eye(8)) + [np.array([.31, -.16, .23, .42, -.14, .29, -.48, .55])]
    fd_blocks = {step: np.zeros((8, 8)) for step in (3e-7, 1e-7, 3e-8, 1e-8)}
    for i, direction in enumerate(directions):
        direction /= np.linalg.norm(direction)
        valid = 0
        want = c @ direction
        for step in fd_blocks:
            delta = direction * step / SCALE
            plus, minus = target + delta, target - delta
            p, pm = sec.predict_branch(plus)
            m, mm = sec.predict_branch(minus)
            op, _ = oracle.predict_branch(plus)
            om, _ = oracle.predict_branch(minus)
            accepted = base == p == m == op == om
            sink.add("tangent_branch_coverage", model=model, case=case, direction=i, step=step,
                     target=base, plus=p, minus=m, oracle_plus=op, oracle_minus=om,
                     minimum_relative_yield_margin=min(margin, pm, mm), accepted=accepted)
            if not accepted:
                fd_blocks[step][:, i:i + 1] = np.nan
                continue
            valid += 1
            independent = (oracle.trial(plus, tangent=False)[0] - oracle.trial(minus, tangent=False)[0]) / (2 * step * SCALE)
            native_fd = (sec.trial(plus, tangent=False, diagnostics=False)[0] -
                         sec.trial(minus, tangent=False, diagnostics=False)[0]) / (2 * step * SCALE)
            if i < 8:
                fd_blocks[step][:, i] = independent
            error = relative(want, native_fd)
            err_ref = relative(want, independent)
            sink.check("native_central_fd", error, limits["smooth_tangent_relative"])
            sink.check("oracle_central_fd", err_ref, limits["smooth_tangent_relative"])
            sink.add("section_tangent_comparison", model=model, case=case, derivative="central_fd", component=i,
                     step=step, native_error=error, oracle_error=err_ref, absolute_error=np.linalg.norm(want - independent))
        assert valid >= limits["minimum_valid_fd_sizes_per_column"], (model, case, i, valid)
    for step, fd in fd_blocks.items():
        if np.all(np.isfinite(fd)):
            for block, slc in BLOCKS.items():
                error = relative(c[slc], fd[slc])
                sink.check("central_fd_block_" + block, error, limits["smooth_tangent_relative"])
                sink.add("section_tangent_comparison", model=model, case=case, derivative="central_fd_block",
                         component=block, step=step, native_error="", oracle_error=error,
                         absolute_error=np.linalg.norm(c[slc] - fd[slc]))


def add_history(sink, limits, model, case, step, sec, target, response):
    s, c, layers = response
    previous_state = sec.state.copy()
    previous_stress = sec.previous_stress
    delta = target - sec.previous_target
    sec.accept(target, layers)
    stress = np.array([layer.stress for layer in layers])
    direct = sec.w @ stress[:, 3:] if not sec.stock else []
    energy_layers = np.array([v.energy for v in layers])
    plastic = np.array([v.state.plastic for v in layers])
    dep = plastic - np.array([v.plastic for v in previous_state])
    diss = np.array([layer.state.dissipation for layer in layers])
    dd = diss - np.array([v.dissipation for v in previous_state])
    echange = sec.w @ (energy_layers - 0.5 * np.einsum("li,ij,lj->l", previous_stress, COMPLIANCE, previous_stress))
    dstress = stress - previous_stress
    quadratic = .5 * sec.w @ np.einsum("li,ij,lj->l", dstress, COMPLIANCE, dstress)
    layer_work = sec.w @ np.einsum("li,li->l", stress, sec.B @ delta)
    previous_resultant = np.einsum("l,lji,lj->i", sec.w, sec.B, previous_stress)
    energy = sec.w @ energy_layers
    if sec.stock:
        previous_shear = target[6:] - delta[6:]
        previous_resultant[6:] = BASELINE_K * previous_shear
        layer_work += s[6:] @ delta[6:]
        energy += 0.5 * BASELINE_K * (target[6:] @ target[6:])
        echange += 0.5 * BASELINE_K * (target[6:] @ target[6:] - previous_shear @ previous_shear)
        quadratic += 0.5 * BASELINE_K * (delta[6:] @ delta[6:])
    work = s @ delta
    probe = state(.13, -.15, .41, .32, -.21, .71, -.09, .29)
    virtual = sec.w @ np.einsum("li,li->l", stress, sec.B @ probe)
    if sec.stock:
        virtual += s[6:] @ probe[6:]
    check = sink.check
    check("virtual_work", abs(s @ probe - virtual), limits["virtual_work_N_per_mm_absolute"])
    check("incremental_work", abs(work - layer_work), limits["virtual_work_N_per_mm_absolute"])
    check("BE_endpoint_work_identity", abs(work - echange - sec.w @ dd - quadratic), limits["energy_N_per_mm_absolute"])
    check("nonnegative_dissipation", max(0., -min(dd)), 0.)
    if step == 1 and not any(v.active for v in layers):
        check("elastic_energy", abs(energy - .5 * target @ c @ target), limits["energy_N_per_mm_absolute"])
    sink.add("section_energy_dissipation", model=model, case=case, step=step,
             energy=energy, energy_change=echange, dissipation=sec.w @ diss, dissipation_increment=sec.w @ dd,
             endpoint_work=work, layer_endpoint_work=layer_work, endpoint_extra_quadratic=quadratic,
             trapezoid_work=.5 * (s + previous_resultant) @ delta,
             virtual_work=s @ probe, layer_virtual_work=virtual)
    sink.add("mixed_loading_comparison", model=model, case=case, step=step, generalized_strain=target,
             resultant=s, direct_shear=direct, tangent=c, branches="".join("P" if v.active else "E" for v in layers),
             energy=energy, dissipation=sec.w @ diss)
    for z, w, f, strain, layer in zip(sec.z, sec.w, sec.f, sec.B @ target, layers):
        sink.add("mixed_layer_history", model=model, case=case, step=step, z=z, weight=w, f=f, strain=strain,
                 stress=layer.stress[:3] if sec.stock else layer.stress, active=layer.active,
                 plastic_mandel=layer.state.plastic, alpha=layer.state.alpha, ezz=layer.ezz,
                 energy=layer.energy, dissipation=layer.state.dissipation)
    return dep


def first_yield(sink):
    for case in ("membrane_shear", "bending_shear", "asymmetric"):
        target = MIXED[case][1]
        for model in (*PROFILES, "S"):
            sec = Section(model, "baseline" if model == "S" else "oracle")
            q = np.array([mises(ELASTIC @ e) for e in sec.B @ target])
            winners = np.isclose(q, max(q), rtol=0., atol=1e-9)
            multiplier = FY / max(q)
            response = sec.trial(multiplier * (1 - 1e-9) * target, tangent=False)[0] / (1 - 1e-9)
            sink.add("mixed_first_yield", model=model, case=case, target=target, load_factor=multiplier,
                     z_active=sec.z[winners], resultant=response)


def mixed(sink, limits):
    for case, (prefix, target) in MIXED.items():
        print("mixed", case, flush=True)
        old = Section("S", "baseline")
        for j, current in enumerate([*prefix, target], 1):
            old.stock.init_step(current, j)
            actual = old.trial(current)
            native_s, native_c = map(np.array, old.stock.response(current))
            sink.check("stock_resultant", absmax((native_s - actual[0]) / SCALE), limits["layer_stress_MPa"] * H)
            sink.check("stock_tangent", relative(native_c, actual[1]), limits["smooth_tangent_relative"])
            add_history(sink, limits, "S", case, j, old, current, actual)
        for model in PROFILES:
            sec, oracle = Section(model, "native"), Section(model, "oracle")
            previous_dep = np.zeros((LAYER_COUNT, 6))
            for j, current in enumerate([*prefix, target], 1):
                actual, reference = sec.trial(current), oracle.trial(current)
                compare(sink, limits, sec, actual, reference, dict(model=model, case=case, step=j))
                branch = sec.predict_branch(current)[0]
                if j == len(prefix) + 1:
                    if case in ("elastic", "unloading"):
                        assert set(branch) == {"E"}, (model, case, branch)
                    if case == "membrane":
                        assert set(branch) == {"P"}
                    if case in ("bending", "pure_shear") and (case == "bending" or model == "P"):
                        assert set(branch) == {"E", "P"}, (model, case, branch)
                    tangent_checks(sink, limits, model, case, sec, oracle, current, actual, reference)
                    if case == "asymmetric":
                        sec.trial(-1.7 * current, tangent=False, diagnostics=False)
                        for point, saved in zip(sec.native, sec.state):
                            live = point.history(committed=True)
                            assert np.array_equal(live.plastic, saved.plastic)
                            assert live.alpha == saved.alpha and live.dissipation == saved.dissipation
                        sink.add("section_history_checks", model=model, case=case, step=j,
                                 discarded_trial=-1.7 * current, accepted_target=current,
                                 independent_layers=len(sec.native), status="pass, committed state unchanged by trials")
                dep = add_history(sink, limits, model, case, j, sec, current, actual)
                oracle.accept(current, reference[2])
                if case == "nonproportional" and j == 2:
                    norms = np.linalg.norm(previous_dep, axis=1) * np.linalg.norm(dep, axis=1)
                    angles = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", previous_dep, dep)[norms > 0] /
                                                         norms[norms > 0], -1, 1)))
                    assert max(angles) > 30.
                    sink.add("nonproportional_flow_angles", model=model, z=sec.z[norms > 0], angles_deg=angles)
                previous_dep = dep
    first_yield(sink)


def zero_shear(sink, limits):
    for case in ("membrane", "bending"):
        prefix, target = MIXED[case]
        for model in PROFILES:
            sec, old = Section(model, "native"), Section("S", "baseline")
            for j, current in enumerate([*prefix, target, .88 * target], 1):
                was = sec.state.copy()
                s, c, layers = sec.trial(current)
                r, a, older = old.trial(current)
                sec.accept(current, layers)
                old.stock.init_step(current, j)
                stock_s, stock_c = map(np.array, old.stock.response(current))
                old.accept(current, older)
                kappas = np.array([3 * (new.alpha - prev.alpha) / (2 * FY) for new, prev in zip(sec.state, was)])
                predicted = sec.w @ (sec.f**2 * G / (1 + 2 * G * kappas))
                values = dict(force_error=absmax(s[:3] - stock_s[:3]), moment_error=absmax(s[3:6] - stock_s[3:6]),
                              tangent_relative=relative(c[:6, :6], stock_c[:6, :6]),
                              plastic_error=max(absmax(x.plastic - y.plastic) for x, y in zip(sec.state, old.state)),
                              alpha_error=max(abs(x.alpha - y.alpha) for x, y in zip(sec.state, old.state)),
                              dissipation_error=abs(sec.w @ [x.dissipation - y.dissipation for x, y in zip(sec.state, old.state)]),
                              transverse_stress=absmax([v.stress[3:] for v in layers]),
                              transverse_coupling=absmax(c[:6, 6:]))
                for key, threshold in dict(force_error=H * limits["layer_stress_MPa"],
                                           moment_error=(sec.w @ abs(sec.z)) * limits["layer_stress_MPa"],
                                           tangent_relative=limits["smooth_tangent_relative"],
                                           plastic_error=limits["layer_history_strain_absolute"],
                                           alpha_error=limits["layer_history_strain_absolute"],
                                           dissipation_error=limits["dissipation_N_per_mm_absolute"],
                                           transverse_stress=0., transverse_coupling=0.).items():
                    sink.check("subspace_" + key, values[key], threshold)
                sink.check("subspace_shear_tangent", relative(c[6:, 6:], predicted * np.eye(2)),
                           limits["analytical_elastic_relative"])
                sink.add("zero_shear_subspace_comparison", model=model, case=case, step=j, **values,
                         plastic_layers=sum(v.active for v in layers), predicted_shear=predicted,
                         shear_yz=c[6, 6], shear_xz=c[7, 7], baseline_shear=a[6, 6],
                         elastic_shear=G * (sec.w @ sec.f**2))


def proportional(sink, limits):
    for model in PROFILES:
        for name, direction in (("YZ", [1., 0.]), ("XZ", [0., 1.]), ("YZ_XZ", [.6, .8])):
            direction = np.array(direction)
            sec, oracle = Section(model, "native"), Section(model, "oracle")
            plastic = np.zeros(LAYER_COUNT)
            dissipated = np.zeros(LAYER_COUNT)
            k = G * (sec.w @ sec.f**2)
            peak = .0054
            peak_q = sec.w @ (sec.f * np.minimum(G * sec.f * peak, TY))
            unload = peak - peak_q / k
            for j, gamma in enumerate((.0006, .0012, .0024, peak, unload, -.0015, -.0051, -.0026, .0057), 1):
                target = np.r_[np.zeros(6), gamma * direction]
                actual, reference = sec.trial(target), oracle.trial(target)
                compare(sink, limits, sec, actual, reference)
                s, c, layers = actual
                tau = np.clip(G * (sec.f * gamma - plastic), -TY, TY)
                current = sec.f * gamma - tau / G
                active = abs(current - plastic) > 1e-14
                dissipated += TY * abs(current - plastic)
                plastic = current
                q, direct = sec.w @ (sec.f * tau), sec.w @ tau
                wanted_energy, wanted_dissipation = sec.w @ (tau**2 / (2 * G)), sec.w @ dissipated
                if j == 5:
                    sink.check("proportional_zero_force", absmax(s[6:]), limits["layer_stress_MPa"] * H)
                sink.check("proportional_stress", absmax(np.array([v.stress[3:] for v in layers]) - tau[:, None] * direction),
                           limits["layer_stress_MPa"])
                sink.check("proportional_generalized_force", absmax(s[6:] - q * direction),
                           limits["layer_stress_MPa"] * (sec.w @ sec.f))
                sink.check("proportional_radial_tangent", abs(direction @ c[6:, 6:] @ direction - G * (sec.w @ (sec.f**2 * ~active))) / k,
                           limits["smooth_tangent_relative"])
                sink.check("proportional_energy", abs(sec.w @ [v.energy for v in layers] - wanted_energy),
                           limits["energy_N_per_mm_absolute"])
                sink.check("proportional_dissipation", abs(sec.w @ [v.state.dissipation for v in layers] - wanted_dissipation),
                           limits["dissipation_N_per_mm_absolute"])
                sink.add("pure_shear_histories", model=model, direction=name, step=j, gamma=gamma,
                         q=s[6:] @ direction, q_analytical_discrete=q,
                         direct=(sec.w @ np.array([v.stress[3:] for v in layers])) @ direction,
                         direct_analytical_discrete=direct, tangent=direction @ c[6:, 6:] @ direction,
                         energy=wanted_energy, dissipation=wanted_dissipation,
                         layer_tau=tau, layer_plastic_gamma=plastic, plastic_layers=sum(active))
                sec.accept(target, layers)
                oracle.accept(target, reference[2])


def stabilized(sink, limits):
    """Compare native activation around the exact first-yield strain and S1 scaling."""
    for model in PROFILES:
        for ratio in (.5, 5., 20., 100.):
            scale = math.sqrt(eta(ratio))
            physical, modified = Section(model, "native"), Section(model, "native", shear_scale=scale)
            analytical_gamma = TY / (G * max(modified.f))
            def activates(gamma):
                return any(v.active for v in modified.trial(np.r_[np.zeros(6), gamma, 0.])[2])
            lower, upper = .99 * analytical_gamma, 1.01 * analytical_gamma
            assert not activates(lower) and activates(upper)
            for _ in range(35):
                middle = .5 * (lower + upper)
                if activates(middle):
                    upper = middle
                else:
                    lower = middle
            measured_gamma = .5 * (lower + upper)
            first_yield_error = abs(measured_gamma - analytical_gamma)
            sink.check("native_stabilized_first_yield", first_yield_error, limits["analytical_yield_strain_absolute"])
            for gamma in (.0012, .0024, .005, .012):
                target = np.r_[np.zeros(6), gamma, 0.]
                transformed = target * scale
                lo, hi = physical.trial(transformed), modified.trial(target)
                sink.check("native_stabilized_scale_stress",
                           absmax([a.stress - b.stress for a, b in zip(lo[2], hi[2])]), limits["layer_stress_MPa"])
                sink.check("native_stabilized_scale_Q",
                           absmax(lo[0][6:] * scale - hi[0][6:]), limits["layer_stress_MPa"] * H)
                sink.check("native_stabilized_scale_tangent", relative(lo[1][6:, 6:] * scale**2, hi[1][6:, 6:]),
                           limits["smooth_tangent_relative"])
                sink.add("native_stabilization_checks", model=model, ratio=ratio, gamma=gamma, q=hi[0][6],
                         q_physical_transformed=lo[0][6], first_yield=measured_gamma,
                         first_yield_analytical=analytical_gamma, first_yield_error=first_yield_error,
                         plastic_layers=sum(v.active for v in hi[2]),
                         dissipation=modified.w @ [v.state.dissipation for v in hi[2]])
                physical.accept(transformed, lo[2])
                modified.accept(target, hi[2])


def mixed_refinement(sink):
    for case in ("bending", "asymmetric", "reloading"):
        prefix, target = MIXED[case]
        for model in PROFILES:
            data = {}
            for count in COUNTS:
                oracle = Section(model, "oracle", count)
                for current in [*prefix, target]:
                    s, c, layers = oracle.trial(current)
                    oracle.accept(current, layers)
                data[count] = (s, c / np.outer(SCALE, SCALE), layers, oracle.w)
            reference = data[max(COUNTS)]
            reference_dissipation = reference[3] @ [v.state.dissipation for v in reference[2]]
            for count, (s, c, layers, weights) in data.items():
                dissipation = weights @ [v.state.dissipation for v in layers]
                sink.add("mixed_thickness_refinement", model=model, case=case, layers=count, resultant=s,
                         membrane_difference=absmax(s[:3] - reference[0][:3]),
                         moment_difference=absmax(s[3:6] - reference[0][3:6]),
                         shear_difference=absmax(s[6:] - reference[0][6:]),
                         tangent_difference=relative(c, reference[1]),
                         active_thickness_fraction=weights @ [v.active for v in layers] / H,
                         dissipation=dissipation, dissipation_difference=dissipation - reference_dissipation)
