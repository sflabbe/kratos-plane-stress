"""Run the actual canonical inputs and check edge reactions. Requires Kratos."""
from contextlib import contextmanager
import os
from pathlib import Path
import shutil
import tempfile
import unittest

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellConstitutiveLawsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
from tests.reference import equal_biaxial_j2
from tests.test_canonical_inputs import GALLERY


@contextmanager
def working_directory(path):
    old = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


class RecordingAnalysis(StructuralMechanicsAnalysis):
    """Test-only observer; the actual examples use the stock analysis class."""
    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.observed = {}

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        mp = self.model['Structure']
        t = round(mp.ProcessInfo[KM.TIME], 8)
        rx = sum(mp.GetNode(i).GetSolutionStepValue(KM.REACTION_X) for i in (2,3))
        ry = sum(mp.GetNode(i).GetSolutionStepValue(KM.REACTION_Y) for i in (3,4))
        bx = sum(n.GetSolutionStepValue(KM.REACTION_X) for n in mp.Nodes)
        by = sum(n.GetSolutionStepValue(KM.REACTION_Y) for n in mp.Nodes)
        self.observed[t] = (rx, ry, bx, by)


class TestCanonicalNative(unittest.TestCase):
    def test_gallery(self):
        for case in sorted(GALLERY.iterdir()):
            with self.subTest(case=case.name), tempfile.TemporaryDirectory() as tmp:
                d = Path(tmp)/'source'
                shutil.copytree(case/'source', d, ignore=shutil.ignore_patterns('vtk_output', '__pycache__'))
                with working_directory(d):
                    parameters = KM.Parameters(Path('ProjectParameters.json').read_text())
                    analysis = RecordingAnalysis(KM.Model(), parameters)
                    analysis.Run()
                if case.name.startswith('no_tension'):
                    targets = {0.25: 300., 1.: 0.}
                else:
                    stress, _ = equal_biaxial_j2(.002, h=1000. if 'hardening' in case.name else 0.)
                    targets = {1.: 20.*stress}
                for time, magnitude in targets.items():
                    rx, ry, bx, by = analysis.observed[time]
                    self.assertAlmostEqual(abs(rx), magnitude, delta=1.)
                    self.assertAlmostEqual(abs(ry), magnitude, delta=1.)
                    self.assertAlmostEqual(bx, 0., delta=.1)
                    self.assertAlmostEqual(by, 0., delta=.1)
                    if magnitude > 1.:
                        self.assertGreater(rx*ry, 0.)


if __name__ == '__main__':
    unittest.main()
