"""Regression tests for the pinned plane-stress J2 replay and flow diagnostics."""

import math
import unittest
from importlib.metadata import PackageNotFoundError, version

from tests.test_upstream_s235 import reference_history
from verification import stock_replay as sr


def has_stock_wheels():
    try:
        return all(version(name) == "10.4.3" for name in sr.PACKAGES[:-1])
    except PackageNotFoundError:
        return False


class TestStockReplay(unittest.TestCase):
    def test_every_archived_increment(self):
        baseline_count = 0
        for case in sr.archived_cases():
            with self.subTest(case=case.name, increments=len(case.strains)):
                calculated = sr.replay(case.strains)
                for actual, replayed in zip(case.stock, calculated, strict=True):
                    self.assertLess(sr.max_difference(actual, replayed.stress), 1e-8)
                if case.name == "s235":
                    baseline_count += len(case.strains)
        self.assertEqual(baseline_count, 511)

    def test_modal_reference_agrees_with_task_01(self):
        for n in sr.ARCHIVED_STEPS:
            strains = sr.strain_history(sr.PATHS["s235"], n)
            for expected, result in zip(reference_history(n), sr.modal_backward_euler(strains), strict=True):
                self.assertLess(sr.max_difference(expected, result.stress), 1e-8)

    def test_one_sided_yield_test_includes_elastic_trial(self):
        def pure_shear_strain(q):
            return (0.0, 0.0, q / (math.sqrt(3.0) * sr.SHEAR))

        interior = pure_shear_strain(sr.FY - 1.0)
        deadband = pure_shear_strain(sr.FY + 0.01)
        for strain in (interior, deadband):
            step, = sr.replay([strain])
            self.assertEqual(step.corrections, 0)
            self.assertEqual(step.stress, sr.elastic(strain))
        tightened, = sr.replay([deadband], 1e-12)
        self.assertEqual(tightened.corrections, 1)
        self.assertAlmostEqual(sr.equivalent(tightened.stress), sr.FY, places=12)

    def test_s235_tolerance_does_not_remove_flow_defect(self):
        history = sr.PATHS["s235"]
        default, = sr.replay(history)
        tight, = sr.replay(history, 1e-12)
        be, = sr.modal_backward_euler(history)
        self.assertEqual((default.corrections, tight.corrections), (2, 4))
        self.assertLess(sr.max_difference(tight.stress, (271.05320251, 124.45316197, 0.0)), 1e-8)
        self.assertLess(abs(sr.equivalent(tight.stress) - sr.FY), sr.FY * 1e-12)
        self.assertGreater(sr.max_difference(tight.stress, be.stress), 19.0)
        increment = sr.subtract(history[0], sr.compliance(tight.stress))
        flow = sr.flow_diagnostics(increment, tight.stress)
        self.assertAlmostEqual(flow["r_flow_euclidean_relative"], 0.17369470, places=7)
        self.assertAlmostEqual(flow["flow_angle_deg"], 10.00271, places=5)

    def test_backward_euler_satisfies_yield_and_flow_on_all_paths(self):
        for name, targets in sr.PATHS.items():
            with self.subTest(case=name):
                strains = list(sr.strain_history(targets, 256))
                previous_strain = previous_stress = sr.ZERO
                for strain, step in zip(strains, sr.modal_backward_euler(strains), strict=True):
                    delta_p = sr.subtract(sr.subtract(strain, previous_strain),
                                          sr.compliance(sr.subtract(step.stress, previous_stress)))
                    residual = sr.equivalent(step.stress) - sr.FY
                    if step.plastic:
                        flow = sr.flow_diagnostics(delta_p, step.stress)
                        self.assertLess(abs(residual), 1e-10)
                        self.assertGreater(flow["lambda_fit"], 0.0)
                        self.assertLess(flow["r_flow_euclidean_relative"], 1e-10)
                        self.assertLess(flow["r_flow_tensor_relative"], 1e-10)
                    else:
                        self.assertLessEqual(residual, 1e-10)
                        self.assertLess(math.hypot(*delta_p), 1e-15)
                    previous_strain, previous_stress = strain, step.stress

    def test_fixed_flow_symmetry_controls(self):
        for case, expected in {
            "pure_shear": (0.0, 0.0, sr.FY / math.sqrt(3.0)),
            "equal_biaxial": (sr.FY, sr.FY, 0.0),
        }.items():
            with self.subTest(case=case):
                targets = sr.PATHS[case]
                result, = sr.replay(targets)
                self.assertEqual(result.corrections, 1)
                self.assertLess(sr.max_difference(result.stress, expected), 1e-10)
                increment = sr.subtract(targets[0], sr.compliance(result.stress))
                self.assertLess(sr.flow_diagnostics(increment, result.stress)["r_flow_tensor"], 1e-15)
        self.assertAlmostEqual(sr.plastic_tensor_norm((0.0, 0.0, 2.0)), math.sqrt(2.0))
        self.assertAlmostEqual(sr.plastic_tensor_norm((1.0, 1.0, 0.0)), math.sqrt(6.0))

    @unittest.skipUnless(has_stock_wheels(), "requires the pinned Kratos v10.4.3 wheels")
    def test_fresh_stock_wheels_on_control_paths(self):
        for name, targets in sr.PATHS.items():
            if name == "s235":
                continue
            with self.subTest(case=name):
                strains = list(sr.strain_history(targets, 64))
                actual, _ = sr.stock_wheel(strains)
                for measured, replayed in zip(actual, sr.replay(strains), strict=True):
                    self.assertLess(sr.max_difference(measured, replayed.stress), 1e-8)


if __name__ == "__main__":
    unittest.main()
