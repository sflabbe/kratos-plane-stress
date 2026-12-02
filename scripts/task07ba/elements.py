"""Bounded controls using the unchanged shell elements and stock elastic wrapper."""
import math
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.StructuralMechanicsApplication  # Registers the elements.
import task07ba_element_probe as probe
from element_harness import ELEMENTS
from kratos_section import INNER_LAWS, _inner_properties
from scripts.task07a.package import csv_rows
from scripts.task07a.qualify import matrix
from .shear import E, G, K_PHYS, NU, eta

DOFS = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z,
        KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z)
SURFACE_MISES = KM.KratosGlobals.GetVariable("VON_MISES_STRESS_TOP_SURFACE")


def new_model(xy, thickness):
    model = KM.Model()
    part = model.CreateModelPart("Task07ba")
    part.SetBufferSize(2)
    part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.VOLUME_ACCELERATION):
        part.AddNodalSolutionStepVariable(variable)
    for i, (x, y) in enumerate(xy, 1):
        part.CreateNewNode(i, x, y, 0)
    for dof in DOFS:
        KM.VariableUtils().AddDof(dof, part)
    props = part.CreateNewProperties(1)
    props[KM.THICKNESS] = thickness
    props[KM.DENSITY] = 0.
    return model, part, props


def system(element, process, count):
    stiffness, residual = KM.Matrix(count, count, 0.), KM.Vector(count, 0.)
    element.CalculateLocalSystem(stiffness, residual, process)
    return matrix(stiffness, count), np.array(list(residual))


class Fixture:
    def __init__(self, family, xy, c, offset, drilling=0.):
        self.family, self.xy = family, np.array(xy)
        self.n = 6 * len(xy)
        self.model, self.part, props = new_model(xy, 2.)
        self.process = self.part.ProcessInfo
        props[KM.STABILIZATION_FACTOR] = drilling
        props[KM.POISSON_RATIO] = NU
        self.trace = probe.Trace()
        props[KM.CONSTITUTIVE_LAW] = probe.make_section(c.tolist(), offset.tolist(), self.trace)
        self.element = self.part.CreateNewElement(ELEMENTS[family], 1, list(range(1, len(xy) + 1)), props)
        self.element.Initialize(self.process)

    def set_target(self, target):
        for node, dofs, (x, y) in zip(self.part.Nodes, target.reshape(-1, 6), self.xy):
            node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(dofs[:3].tolist()))
            node.SetSolutionStepValue(KM.ROTATION, KM.Array3(dofs[3:].tolist()))
            if self.family.endswith("cr"):
                node.X, node.Y, node.Z = x + dofs[0], y + dofs[1], dofs[2]

    def evaluate(self, target):
        self.set_target(target)
        c, r = system(self.element, self.process, self.n)
        trace = self.trace.take()
        assert all(t.action == "response" and t.provided and t.stress and t.tangent for t in trace)
        return c, r, np.array([t.strain for t in trace])


def element_row(sink, family, case, mode, value, reference, error, status):
    sink.add("element_interface_checks", element=family, case=case, mode=mode,
             observed=value, reference=reference, relative_or_absolute_error=error, status=status)


def kinematics(sink, limits):
    for family in ELEMENTS:
        xy = np.array([(0., 0.), (4., 0.), (4., 3.), (0., 3.)])
        xy = xy[:3] if family.startswith("CSDSG3") else xy
        elastic = np.diag([4e5, 4e5, 1e5, 1.4e5, 1.4e5, 4e4, 1.2e5, 1.2e5])
        fixture = Fixture(family, xy, elastic, np.zeros(8))
        x, y = xy.T
        shear_slots = (6, 7) if family.startswith("CSDSG3") else (7, 6)
        amplitude = 1e-6
        fields = (("axial_x", 0, x, 0, 1.), ("axial_y", 1, y, 1, 1.),
                  ("engineering_xy", 0, y, 2, 1.), ("curvature_xx", 4, x, 3, 1.),
                  ("curvature_yy", 3, y, 4, -1.),
                  ("twist_from_rotation_x", 3, x, 5, -1.),
                  ("twist_from_rotation_y", 4, y, 5, 1.),
                  ("slope_x", 2, x, shear_slots[0], 1.),
                  ("slope_y", 2, y, shear_slots[1], 1.))
        for name, dof, values, slot, sign in fields:
            target = np.zeros((len(xy), 6))
            target[:, dof] = amplitude * values
            if name == "engineering_xy":
                target[:, 0] *= .5
                target[:, 1] = .5 * amplitude * x
            strains = []
            for sign_of_target in (1, -1):
                current = sign_of_target * target.ravel()
                if family.endswith("cr"):
                    fixture = Fixture(family, xy, elastic, np.zeros(8))
                    fixture.evaluate(np.zeros(fixture.n))
                    fixture.set_target(current)
                    probe.finalize_iteration(fixture.element, fixture.process)
                strains.append(fixture.evaluate(current)[2])
            plus, minus = strains
            strain = (plus - minus) / (2 * amplitude)
            error = max(abs(strain[:, slot] - sign))
            if name.startswith("slope"):
                error = max(error, max(abs(strain[:, 13 - slot])))
            # The co-rotational trace uses the current frame at each finite perturbation.
            threshold = 1e-6 if family.endswith("cr") else limits["element_linear_relative"]
            status = "PASS" if error <= threshold else "FAIL"
            sink.check("native_kinematic_slot", error, threshold)
            element_row(sink, family, name, "central normalized strain", strain, [slot, sign], error, status)
        if not family.endswith("cr"):
            target = (np.arange(fixture.n) % 7 - 3) * .0002
            _, _, assembly = fixture.evaluate(target)
            fixture.element.CalculateOnIntegrationPoints(SURFACE_MISES, fixture.process)
            output = fixture.trace.take()
            probe.finalize_step(fixture.element, fixture.process)
            finalized = fixture.trace.take()
            for mode, trace in (("output", output), ("finalize", finalized)):
                error = np.max(abs(np.array([t.strain for t in trace]) - assembly))
                sink.check("native_" + mode + "_strain", error, 1e-12)
                expected_provided = mode == "finalize" or family == "CSDSG3"
                sink.check("native_provided_flag", sum(t.provided != expected_provided for t in trace), 0.)
                element_row(sink, family, mode, "PROVIDED/STRESS/TANGENT",
                            [[t.action, int(t.provided), int(t.stress), int(t.tangent)] for t in trace],
                            [int(expected_provided), "assembly target"], error, "PASS")
            for mode in ("lhs", "rhs"):
                getattr(probe, mode)(fixture.element, fixture.process)
                trace = fixture.trace.take()
                expect_tangent = mode == "lhs" or family == "MITC4"
                wrong = sum(not t.provided or not t.stress or t.tangent != expect_tangent for t in trace)
                sink.check("native_separate_response_flags", wrong, 0.)
                element_row(sink, family, mode, "PROVIDED/STRESS/TANGENT",
                            [[int(t.provided), int(t.stress), int(t.tangent)] for t in trace],
                            [1, 1, int(expect_tangent)], wrong, "PASS")


def quad_eas(xy, strain_operators):
    """Independent five-mode interpolation and physical area weights."""
    origin = np.array([-1, 1, 1, -1]), np.array([-1, -1, 1, 1])

    def jac(xi, yi):
        sx, sy = origin
        return np.vstack((sx * (1 + sy * yi), sy * (1 + sx * xi))) @ xy / 4

    a, b, c, d = jac(0, 0).ravel()
    conversion = np.array([[a*a, c*b, 2*a*b], [b*c, d*d, 2*c*d], [a*c, b*d, a*d+b*c]])
    positions = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1)]) / math.sqrt(3)
    weights, modes = [], []
    for xi, yi in positions:
        area = np.linalg.det(jac(xi, yi))
        enhanced = np.array([[xi, 0, 0, 0, xi * yi], [0, yi, 0, 0, -xi * yi],
                             [0, 0, xi, yi, xi**2 - yi**2]])
        weights.append(area)
        modes.append(np.vstack((np.linalg.solve(conversion, enhanced) * np.linalg.det(jac(0, 0)) / area,
                                np.zeros((5, 5)))))
    # Verify the Gauss point association from the measured membrane derivative.
    measured = strain_operators[:, 0, 0]
    predicted = []
    for xi, yi in positions:
        predicted.append((np.linalg.solve(jac(xi, yi), [-.25 * (1 - yi), -.25 * (1 - xi)]))[0])
    assert np.allclose(measured, predicted, atol=1e-12), (measured, predicted)
    return np.array(weights), np.array(modes)


def independent_assembly(weights, b, tangent, offset, u, modes=None):
    product = lambda left, material, right: np.einsum("l,lik,ij,ljn->kn", weights, left, material, right)
    k = product(b, tangent, b)
    residual = -(k @ u + np.einsum("l,lik,i->k", weights, b, offset))
    if modes is None:
        return k, residual
    hessian = product(modes, tangent, modes)
    coupling = product(modes, tangent, b)
    enhanced_residual = -(coupling @ u + np.einsum("l,lik,i->k", weights, modes, offset))
    return (k - coupling.T @ np.linalg.solve(hessian, coupling),
            residual - coupling.T @ np.linalg.solve(hessian, enhanced_residual))


def synthetic(sink, limits):
    base = np.diag([390., 360., 115., 105., 87., 45., 162., 145.]) * 1000
    base[0, 1] = base[1, 0] = 70_000
    ms, bs = np.zeros((8, 8)), np.zeros((8, 8))
    for block, row, values in ((ms, 0, [[39, -25], [13, -32], [-31, 16]]),
                               (bs, 3, [[19, -13], [14, -12], [5, 15]])):
        block[row:row+3, 6:] = np.array(values) * 1000
        block[6:, row:row+3] = block[row:row+3, 6:].T
    offset = np.array([14., -4., 3., 1., 6., -2., 12., -8.])
    for family, xy in (("CSDSG3", [(0., 0.), (4., 0.), (3.4, 3.)]),
                       ("MITC4", [(0., 0.), (4., 0.), (4.4, 3.2), (-.25, 2.8)])):
        print("synthetic", family, flush=True)
        fixture = Fixture(family, xy, base, np.zeros(8))
        basis = np.eye(fixture.n)
        b = np.stack([fixture.evaluate(vector)[2] for vector in basis], axis=2)
        u = .0008 * np.sin(.39 * np.arange(fixture.n))
        if family == "MITC4":
            weights, modes = quad_eas(np.array(xy), b)
            omitted_norm = np.linalg.norm(np.einsum("l,lik,ij,ljn->kn", weights, modes, ms, b))
            sink.check("EAS_membrane_shear_discriminator", max(0., 1. - omitted_norm), 0.)
        else:
            weights, modes = np.repeat(.5 * 4 * 3 / 3, 3), None
            omitted_norm = None
        native_base = fixture.evaluate(u)[0]
        for label, tangent, initial in (("membrane_shear", base + ms, np.zeros(8)),
                                        ("bending_shear", base + bs, np.zeros(8)),
                                        ("both_blocks_and_shear_load", base + ms + bs, offset)):
            assert min(np.linalg.eigvalsh(tangent)) > 0
            actual = Fixture(family, xy, tangent, initial)
            k, r, strain = actual.evaluate(u)
            wanted_k, wanted_r = independent_assembly(weights, b, tangent, initial, u, modes)
            error = max(np.linalg.norm(k - wanted_k) / np.linalg.norm(wanted_k),
                        np.linalg.norm(r - wanted_r) / np.linalg.norm(wanted_r))
            effect = np.linalg.norm(k - native_base) / np.linalg.norm(native_base)
            sink.check("synthetic_assembly_and_schur", error, limits["element_linear_relative"])
            sink.check("synthetic_discriminator", max(0., 1e-3 - effect), 0.)
            direction = np.cos(.64 * np.arange(fixture.n))
            step = 1e-6
            plus = actual.evaluate(u + step * direction)[1]
            minus = actual.evaluate(u - step * direction)[1]
            fd_error = np.linalg.norm((minus - plus) / (2 * step) - k @ direction) / np.linalg.norm(k @ direction)
            sink.check("synthetic_residual_fd", fd_error, limits["element_linear_relative"])
            element_row(sink, family, label, "relative stiffness effect and EAS coupling norm",
                        [effect, omitted_norm, fd_error], ["B^T D B; full Schur; residual FD"], error, "PASS")
            if family == "MITC4":
                actual.evaluate(np.zeros_like(u))
                actual.set_target(u)
                probe.finalize_iteration(actual.element, actual.process)
                after = actual.evaluate(u)[2]
                enhanced_force = np.einsum("l,lik,li->k", weights, modes, after @ tangent.T + initial)
                normalized = np.linalg.norm(enhanced_force) / max(np.linalg.norm(r), 1.)
                sink.check("synthetic_EAS_enhanced_equilibrium", normalized, limits["element_linear_relative"])
                element_row(sink, family, label, "EAS enhanced equilibrium after callback",
                            [np.linalg.norm(after - strain)], [0.], normalized, "PASS")


def plate(sink):
    length = 60.
    history = Path("results/structural_benchmarks")
    p01 = {r["family"]: r for r in csv_rows(history / "mesh_refinement.csv")
           if (r["case"], r["law"], r["nx"], r["segment"], r["endpoint"]) == ("P01", "E", "12", "1", "True")}
    assert p01.keys() == {"CSDSG3", "MITC4"}
    for r in csv_rows(history / "combined_membrane_bending.csv"):
        if (r["series"], r["law"], r["segment"], r["endpoint"]) == ("primary", "P", "2", "True"):
            sink.add("structural_baseline_anchors", case="B02", element=r["family"], deck=r["run"],
                     archived=[float(r["Fx_N"]), float(r["My_Nmm"]), float(r["native_section_dN_dk_replay_Nmm"])],
                     fresh=[], status="historical axial force N, end moment N mm, and section derivative N mm")
    for family in ("CSDSG3", "MITC4"):
        for h in (2., .5, .1):
            wave = math.pi / length
            rigidity = E * h**3 / (12 * (1 - NU**2))
            pressure = float(p01[family]["pressure_MPa"]) * (h / 2.)**3
            reference = pressure / (4 * rigidity * wave**4)
            mindlin = reference + pressure / (2 * wave**2 * K_PHYS * G * h)
            for n in (4, 8, 12):
                spacing = length / n
                nside = n + 1
                max_edge = spacing * (math.sqrt(2) if family == "CSDSG3" else 1.)
                factor = eta(max_edge / h)
                xy = np.array([(i * spacing, j * spacing) for j in range(nside) for i in range(nside)])
                for mode in ("stock", "cancel_eta"):
                    model, part, props = new_model(xy, h)
                    props[KM.CONSTITUTIVE_LAW] = CLA.ThicknessIntegratedIsotropicConstitutiveLaw()
                    sub = _inner_properties(part, INNER_LAWS["E"][0])
                    props.AddSubProperties(sub)
                    if mode == "cancel_eta":
                        for name in ("SHEAR_MODULUS_YZ", "SHEAR_MODULUS_XZ"):
                            sub[KM.KratosGlobals.GetVariable(name)] = G / factor
                    total_dofs = 3 * len(xy)
                    k = np.zeros((total_dofs, total_dofs))
                    element_id = 0
                    for j in range(n):
                        for i in range(n):
                            corner = j * nside + i
                            a, b, c, d = corner, corner + 1, corner + 1 + nside, corner + nside
                            cells = [(a, b, c), (a, c, d)] if family == "CSDSG3" else [(a, b, c, d)]
                            for nodes in cells:
                                element_id += 1
                                elem = part.CreateNewElement(ELEMENTS[family], element_id, [p + 1 for p in nodes], props)
                                elem.Initialize(part.ProcessInfo)
                                ke, _ = system(elem, part.ProcessInfo, 6 * len(nodes))
                                local = (6 * np.arange(len(nodes))[:, None] + [2, 3, 4]).ravel()
                                indices = (3 * np.array(nodes)[:, None] + [0, 1, 2]).ravel()
                                k[np.ix_(indices, indices)] += ke[np.ix_(local, local)]
                    free = np.ones(total_dofs, dtype=bool)
                    x, y = xy.T
                    edge_x = (x == 0) | (x == length)
                    edge_y = (y == 0) | (y == length)
                    free[0::3] = ~(edge_x | edge_y)
                    free[1::3] = ~edge_x
                    free[2::3] = ~edge_y
                    force = np.zeros(total_dofs)
                    force[0::3] = pressure * spacing**2 * np.sin(wave * x) * np.sin(wave * y)
                    u = np.zeros(total_dofs)
                    u[free] = np.linalg.solve(k[np.ix_(free, free)], force[free])
                    residual = (k @ u - force)[free]
                    error = np.linalg.norm(residual) / np.linalg.norm(force[free])
                    sink.check("elastic_plate_equilibrium", error, 1e-8)
                    center = u[3 * (n // 2 * nside + n // 2)]
                    sink.add("elastic_plate_controls", element=family, cells_per_side=n, thickness=h,
                             ratio=max_edge / h, eta=factor, mode=mode, pressure=pressure, w_center=center,
                             kirchhoff=reference, mindlin=mindlin, deviation=center / mindlin - 1,
                             relative_equilibrium_residual=error)
                    element_row(sink, family, "P01 elastic single mode", mode, [h, n, center],
                                [mindlin], center / mindlin - 1, "measured spatial error")
                    if h == 2. and n == 12 and mode == "stock":
                        archived = float(p01[family]["W_mm"])
                        error = abs(center / archived - 1)
                        sink.check("P01_historical_elastic_anchor", error, 1e-8)
                        sink.add("structural_baseline_anchors", case="P01", element=family, deck=p01[family]["run"],
                                 archived=[archived], fresh=[center], status="matched center deflection in mm")


def run(sink, limits):
    print("native strain layout and lifecycle", flush=True)
    kinematics(sink, limits)
    synthetic(sink, limits)
    print("P01 bounded linear plate controls", flush=True)
    plate(sink)
