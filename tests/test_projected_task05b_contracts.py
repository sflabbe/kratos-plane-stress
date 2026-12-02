"""Task 05b extended response-contract checks for PlaneStressJ2ProjectedLaw.

Run against BOTH the unmodified (baseline) and fused-response (optimized)
native extension; the same test must pass on both and produce identical
numbers (the local integration algorithm is unchanged):

  8.2 internally calculated strain (USE_ELEMENT_PROVIDED_STRAIN disabled,
      valid deformation gradient provided through Parameters)
  8.3 output dimensions / untouched buffers (resize, tangent-only leaves the
      stress vector untouched, stress-only leaves the tangent untouched)
  8.4 material history (trial idempotence, trial A then B, rejected trial
      then a different accepted target, multiple trials then one finalize,
      clone independence, reinitialization, elastic unloading and renewed
      yielding)
  8.5 numerical failure behavior (material parameter validation, non-finite
      strain) — the optimization must not remove safeguards

8.1 (initial strain/stress) needs the native InitialState API, which the
pinned v10.4.3 Python bindings do not expose; it is covered by the native
probe bench/task05b_initial_state_probe.cpp.

N, mm, MPa.
"""
import math
import unittest

import KratosMultiphysics as KM
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from tests.common import MaterialPoint

STRESS_POISON = -777.0
TANGENT_POISON = -999.0
MEASURES = ("PK2", "PK1", "Kirchhoff", "Cauchy")


def set_options(point, stress, tangent, element_strain=True):
    options = KM.Flags()
    options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, element_strain)
    options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, stress)
    options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, tangent)
    point.parameters.SetOptions(options)


def poison(point):
    for i in range(3):
        point.stress[i] = STRESS_POISON
        for j in range(3):
            point.tangent[i, j] = TANGENT_POISON


def response(point, strain, stress, tangent, measure="PK2"):
    set_options(point, stress, tangent)
    poison(point)
    for i, value in enumerate(strain):
        point.strain[i] = value
    getattr(point.law, "CalculateMaterialResponse" + measure)(point.parameters)
    return (tuple(point.stress[i] for i in range(3)),
            tuple(tuple(point.tangent[i, j] for j in range(3)) for i in range(3)))


def committed(point):
    law = point.law
    ep = law.GetValue(SCL.SHELL_CL_PLASTIC_STRAIN_VECTOR)
    return (tuple(ep[i] for i in range(3)),
            law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN),
            law.GetValue(SCL.SHELL_CL_PLASTIC_DISSIPATION))


def preloaded(history):
    point = MaterialPoint("projected")
    for strain in history:
        point.evaluate(strain, commit=True)
    return point


def cauchy_green_voigt(F):
    """3-component Cauchy-Green strain [E11, E22, 2*E12] from a 3x3 F."""
    C = [[sum(F[k][i] * F[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    return ((0.5 * (C[0][0] - 1.0), 0.5 * (C[1][1] - 1.0), C[0][1]))


class TestInternallyCalculatedStrain(unittest.TestCase):
    """8.2: USE_ELEMENT_PROVIDED_STRAIN disabled; the law derives the strain
    from the deformation gradient through the pinned CalculateCauchyGreenStrain."""

    def test_deformation_gradient_response_matches_element_strain(self):
        histories = ((), ((0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008)))
        # Small-strain-compatible F = I + H with symmetric H (pure Cauchy-Green).
        H = ((0.0022, 0.0004, 0.0006),
             (0.0004, 0.0018, -0.0002),
             (0.0006, -0.0002, 0.0))
        F = [[1.0 + H[i][j] if i < 2 and j < 2 else (1.0 if i == j else 0.0)
              for j in range(3)] for i in range(3)]
        F[2][2] = 1.0 / (F[0][0] * F[1][1] - F[0][1] * F[1][0])  # det F = 1, not required
        F = [[1.0 + H[i][j] if (i < 2 and j < 2) else (1.0 if i == j else 0.0)
              for j in range(3)] for i in range(3)]
        strain = cauchy_green_voigt(F)
        for history in histories:
            point = preloaded(history)
            before = committed(point)
            for measure in MEASURES:
                with self.subTest(history=history, measure=measure):
                    set_options(point, True, True, element_strain=False)
                    Fm = KM.Matrix(3, 3)
                    for i in range(3):
                        for j in range(3):
                            Fm[i, j] = F[i][j]
                    point.parameters.SetDeformationGradientF(Fm)
                    poison(point)
                    getattr(point.law, "CalculateMaterialResponse" + measure)(point.parameters)
                    s_auto = tuple(point.stress[i] for i in range(3))
                    c_auto = tuple(tuple(point.tangent[i, j] for j in range(3)) for i in range(3))
                    # Same target strain through the element-provided path.
                    s_ref, c_ref = response(point, strain, True, True, measure)
                    for a, b in zip(s_auto, s_ref):
                        self.assertAlmostEqual(a, b, delta=1e-9 * max(1.0, abs(b)))
                    for ra, rb in zip(c_auto, c_ref):
                        for a, b in zip(ra, rb):
                            self.assertAlmostEqual(a, b, delta=1e-9 * max(1.0, abs(b)))
                    self.assertEqual(committed(point), before)


class TestOutputDimensions(unittest.TestCase):
    """8.3: valid requests with resized / poisoned output buffers."""

    def test_resize_and_untouched_buffers(self):
        point = preloaded(((0.002, 0.0, 0.0),))
        target = (0.0025, 0.0008, 0.0008)
        before = committed(point)
        for measure in MEASURES:
            with self.subTest(measure=measure):
                # tangent-only: stress buffer must stay poisoned
                s, c = response(point, target, False, True, measure)
                self.assertEqual(s, (STRESS_POISON,) * 3)
                self.assertNotEqual(c, ((TANGENT_POISON,) * 3,) * 3)
                # stress-only: tangent buffer must stay poisoned
                s, c = response(point, target, True, False, measure)
                self.assertNotEqual(s, (STRESS_POISON,) * 3)
                self.assertEqual(c, ((TANGENT_POISON,) * 3,) * 3)
                # empty output buffers are resized by the law
                set_options(point, True, True)
                point.strain[0], point.strain[1], point.strain[2] = target
                empty_v = KM.Vector()
                empty_m = KM.Matrix()
                point.parameters.SetStressVector(empty_v)
                point.parameters.SetConstitutiveMatrix(empty_m)
                point.law.CalculateMaterialResponsePK2(point.parameters)
                self.assertEqual(len(empty_v), 3)
                self.assertEqual((empty_m.Size1(), empty_m.Size2()), (3, 3))
                # restore normal buffers for the next measure
                point.parameters.SetStressVector(point.stress)
                point.parameters.SetConstitutiveMatrix(point.tangent)
                self.assertEqual(committed(point), before)


class TestMaterialHistory(unittest.TestCase):
    """8.4: committed-state semantics under trial/finalize sequences."""

    def test_trial_idempotence(self):
        point = preloaded(((0.002, 0.0, 0.0),))
        target = (0.0026, 0.0008, 0.0008)
        before = committed(point)
        r1 = response(point, target, True, True)
        r2 = response(point, target, True, True)
        self.assertEqual(r1, r2)
        self.assertEqual(committed(point), before)

    def test_trial_a_then_trial_b(self):
        point = preloaded(((0.002, 0.0, 0.0),))
        before = committed(point)
        a = (0.0026, 0.0008, 0.0008)
        b = (-0.003, 0.001, -0.002)
        response(point, a, True, True)
        self.assertEqual(committed(point), before)
        # B's response must not depend on the preceding trial A
        fresh = preloaded(((0.002, 0.0, 0.0),))
        self.assertEqual(response(point, b, True, True), response(fresh, b, True, True))
        self.assertEqual(committed(point), before)

    def test_rejected_trial_then_accepted_target(self):
        history = ((0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008))
        dirty, clean = preloaded(history), preloaded(history)
        before = committed(dirty)
        response(dirty, (-0.004, 0.002, -0.003), True, True)   # rejected trial
        response(dirty, (0.005, -0.002, 0.001), False, True)   # rejected trial
        self.assertEqual(committed(dirty), before)
        target = (0.0022, 0.002, 0.0026)
        dirty.evaluate(target, commit=True)
        clean.evaluate(target, commit=True)
        self.assertEqual(committed(dirty), committed(clean))

    def test_multiple_trials_one_finalize(self):
        history = ((0.002, 0.0, 0.0),)
        a, b = preloaded(history), preloaded(history)
        before = committed(a)
        for t in ((0.0025, 0.0005, 0.0), (0.0021, -0.0004, 0.0009), (0.0024, 0.0002, -0.0005)):
            response(a, t, True, True)
        self.assertEqual(committed(a), before)  # no commit during trials
        target = (0.0023, 0.0001, 0.0007)
        for i, value in enumerate(target):
            a.strain[i] = value
        a.law.FinalizeMaterialResponsePK2(a.parameters)
        b.evaluate(target, commit=True)
        self.assertEqual(committed(a), committed(b))

    def test_clone_independence(self):
        point = preloaded(((0.002, 0.0, 0.0),))
        clone = point.law.Clone()
        # drive the clone through its own history
        cpoint = MaterialPoint("projected")
        cpoint.law = clone
        cpoint.law.InitializeMaterial(cpoint.props, cpoint.geometry, cpoint.shape)
        target = (0.003, 0.001, 0.0)
        set_options(cpoint, True, True)
        for i, value in enumerate(target):
            cpoint.strain[i] = value
        cpoint.law.CalculateMaterialResponsePK2(cpoint.parameters)
        cpoint.law.FinalizeMaterialResponsePK2(cpoint.parameters)
        # the original must be untouched
        self.assertEqual(committed(point), committed(preloaded(((0.002, 0.0, 0.0),))))
        self.assertEqual(response(point, (0.0022, 0.0, 0.0), True, True),
                         response(preloaded(((0.002, 0.0, 0.0),)), (0.0022, 0.0, 0.0), True, True))

    def test_reinitialization(self):
        point = preloaded(((0.0026, 0.0008, 0.0008),))
        self.assertNotEqual(committed(point), ((0.0, 0.0, 0.0), 0.0, 0.0))
        point.law.InitializeMaterial(point.props, point.geometry, point.shape)
        self.assertEqual(committed(point), ((0.0, 0.0, 0.0), 0.0, 0.0))
        virgin = MaterialPoint("projected")
        self.assertEqual(response(point, (0.0025, 0.0008, 0.0008), True, True),
                         response(virgin, (0.0025, 0.0008, 0.0008), True, True))

    def test_elastic_unloading_and_renewed_yielding(self):
        point = preloaded(((0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008)))
        history = ((-0.004, 0.002, -0.003), (0.005, -0.002, 0.001), (0.004, 0.003, 0.002))
        reference = preloaded(((0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008)))
        for strain in history:
            s, c = response(point, strain, True, True)
            rs, rc = response(reference, strain, True, True)
            self.assertEqual((s, c), (rs, rc))
            point.evaluate(strain, commit=True)
            reference.evaluate(strain, commit=True)
            self.assertEqual(committed(point), committed(reference))


class TestFailureBehavior(unittest.TestCase):
    """8.5: numerical safeguards are retained (same errors as the baseline)."""

    def _make_bad(self, prop, value):
        point = MaterialPoint("projected")
        point.props.SetValue(prop, value)
        point.law.InitializeMaterial(point.props, point.geometry, point.shape)
        return point

    def test_invalid_material_parameters_raise(self):
        for prop, value in ((KM.YOUNG_MODULUS, -1.0), (KM.YOUNG_MODULUS, 0.0),
                            (KM.POISSON_RATIO, 0.5), (KM.POISSON_RATIO, -1.5),
                            (KM.YIELD_STRESS, 0.0), (KM.YIELD_STRESS, -235.0)):
            with self.subTest(prop=str(prop), value=value):
                point = self._make_bad(prop, value)
                set_options(point, True, True)
                for i, value2 in enumerate((0.005, 0.0, 0.0)):
                    point.strain[i] = value2
                with self.assertRaises(RuntimeError):
                    point.law.CalculateMaterialResponsePK2(point.parameters)

    def test_nonfinite_strain_raises(self):
        point = MaterialPoint("projected")
        set_options(point, True, True)
        point.strain[0] = float("nan")
        point.strain[1] = 0.0
        point.strain[2] = 0.0
        with self.assertRaises(RuntimeError):
            point.law.CalculateMaterialResponsePK2(point.parameters)

    def test_check_requires_yield_stress(self):
        point = MaterialPoint("projected")
        props = point.props
        # Properties without YIELD_STRESS: emulate by checking a fresh Properties
        bad = KM.Properties(999)
        bad.SetValue(KM.YOUNG_MODULUS, 210000.0)
        bad.SetValue(KM.POISSON_RATIO, 0.3)
        with self.assertRaises(RuntimeError):
            point.law.Check(bad, point.geometry, point.mp.ProcessInfo)


if __name__ == "__main__":
    unittest.main()
