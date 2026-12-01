"""Native contact gallery regression. Explicitly fails to import without the custom build."""
from pathlib import Path
import os
import shutil
import tempfile
import unittest

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellContactApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
from tests.test_contact_canonical_inputs import GALLERY, EXPECTED


class RecordingAnalysis(StructuralMechanicsAnalysis):
    def __init__(self, model, parameters):
        super().__init__(model, parameters)
        self.observed = {}

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        part = self.model["Structure"]
        time = round(part.ProcessInfo[KM.TIME], 8)
        def result(ids):
            return tuple(sum(part.GetNode(i).GetSolutionStepValue(v) for i in ids) for v in
                         (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z, KM.REACTION_MOMENT_Y))
        area = sum(c.ReferenceOverlapArea() for c in part.Conditions if hasattr(c, "ReferenceOverlapArea"))
        uz = tuple(part.GetNode(i).GetSolutionStepValue(KM.DISPLACEMENT_Z) for i in range(5,9))
        self.observed[time] = (result(range(1,5)), result(range(5,9)), area, uz)


class TestContactCanonicalNative(unittest.TestCase):
    def test_gallery(self):
        for name, area in EXPECTED.items():
            with self.subTest(case=name), tempfile.TemporaryDirectory() as tmp:
                d = Path(tmp)/"source"
                shutil.copytree(GALLERY/name/"source", d, ignore=shutil.ignore_patterns("vtk_output", "__pycache__"))
                old = Path.cwd()
                try:
                    os.chdir(d)
                    analysis = RecordingAnalysis(KM.Model(), KM.Parameters(Path("ProjectParameters.json").read_text()))
                    analysis.Run()
                finally:
                    os.chdir(old)
                if name == "normal_free_dofs":
                    for time, (master, slave, actual_area, uz) in analysis.observed.items():
                        self.assertAlmostEqual(actual_area, area, delta=1e-8)
                        self.assertAlmostEqual(abs(master[2]), 20.*time, delta=1e-5)
                        self.assertAlmostEqual(slave[2], 0., delta=1e-5)
                        for value in uz:
                            self.assertAlmostEqual(value, .05-.1*time, delta=1e-8)
                    self.assertEqual(len(analysis.observed),4)
                    continue
                if name == "friction_cycle":
                    targets = {1.: (20.,0.), 2.: (20.,1.), 3.: (20.,6.), 4.: (0.,0.), 5.: (0.,0.), 6.: (20.,0.)}
                else:
                    targets = {1.: (2.*max(0.,.1-(.05 if name=="normal_full_overlap" else 0.))*area, 0.)}
                for t,(normal,tangent) in targets.items():
                    master,slave,actual_area,_ = analysis.observed[t]
                    self.assertAlmostEqual(actual_area, area, delta=1e-8)
                    for i,target in enumerate((tangent,0.,normal)):
                        self.assertAlmostEqual(abs(master[i]),target,delta=1e-5)
                        self.assertAlmostEqual(abs(slave[i]),target,delta=1e-5)
                        self.assertAlmostEqual(master[i]+slave[i],0.,delta=1e-5)
                    self.assertAlmostEqual(abs(master[3]),tangent,delta=1e-5)
                    self.assertAlmostEqual(abs(slave[3]),2.*tangent if name=="friction_cycle" else 0.,delta=1e-5)
                    if tangent > 0:
                        self.assertGreater(master[3]*slave[3], 0.)


if __name__ == "__main__":
    unittest.main()
