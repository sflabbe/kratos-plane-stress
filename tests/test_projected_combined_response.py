"""Task 05b: combined response must match separate requests at fixed history.

Run against BOTH the unmodified and optimized native extension. These are
contract tests, not a test of the number of calls or timing. N, mm, MPa.
"""
import unittest

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from tests.common import MaterialPoint

STRESS_POISON = -777.0
TANGENT_POISON = -999.0
MEASURES = ("PK2", "PK1", "Kirchhoff", "Cauchy")


def response(point, strain, stress, tangent, measure="PK2"):
    options = KM.Flags()
    options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
    options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, stress)
    options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, tangent)
    point.parameters.SetOptions(options)
    for i, value in enumerate(strain):
        point.strain[i] = value
        point.stress[i] = STRESS_POISON
        for j in range(3):
            point.tangent[i, j] = TANGENT_POISON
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


class TestProjectedCombinedResponse(unittest.TestCase):
    def test_all_measures_and_response_flags(self):
        histories = ((), ((0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008)))
        targets = ((0.0002, 0.0, 0.0), (0.0022, 0.002, 0.0026),
                   (0.0025, 0.0008, 0.0008), (-0.002, 0.0, -0.001))
        for history in histories:
            point = preloaded(history)
            before = committed(point)
            for target in targets:
                for measure in MEASURES:
                    with self.subTest(history=history, target=target, measure=measure):
                        s, c = response(point, target, True, True, measure)
                        q = point.law.GetValue(SMA.VON_MISES_STRESS)
                        only_s, untouched_c = response(point, target, True, False, measure)
                        untouched_s, only_c = response(point, target, False, True, measure)
                        self.assertEqual(s, only_s)
                        self.assertEqual(c, only_c)
                        self.assertEqual(point.law.GetValue(SMA.VON_MISES_STRESS), q)
                        self.assertEqual(untouched_s, (STRESS_POISON,) * 3)
                        self.assertEqual(untouched_c, ((TANGENT_POISON,) * 3,) * 3)
                        self.assertEqual(response(point, target, False, False, measure),
                                         ((STRESS_POISON,) * 3, ((TANGENT_POISON,) * 3,) * 3))
                        self.assertEqual(committed(point), before)

    def test_rejected_trial_then_finalize_different_target(self):
        history = ((0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008))
        dirty, clean = preloaded(history), preloaded(history)
        before = committed(dirty)
        response(dirty, (-0.004, 0.002, -0.003), True, True)
        response(dirty, (0.005, -0.002, 0.001), False, True)
        self.assertEqual(committed(dirty), before)
        target = (0.0022, 0.002, 0.0026)
        # Finalize without a trial at this target: stale trial data must not be used.
        for i, value in enumerate(target):
            dirty.strain[i] = value
        dirty.law.FinalizeMaterialResponsePK2(dirty.parameters)
        clean.evaluate(target, commit=True)
        self.assertEqual(committed(dirty), committed(clean))
        next_target = (0.001, -0.001, 0.002)
        self.assertEqual(response(dirty, next_target, True, True),
                         response(clean, next_target, True, True))


if __name__ == "__main__":
    unittest.main()
