"""Static checks on the standalone gallery; no Kratos build needed."""
import ast
import json
from pathlib import Path
import unittest

GALLERY = Path(__file__).resolve().parents[1] / 'examples/structural_mechanics/validation'


class TestCanonicalInputs(unittest.TestCase):
    def test_self_contained_cases(self):
        cases = sorted(GALLERY.iterdir())
        self.assertEqual(len(cases), 4)
        launchers = set()
        for case in cases:
            with self.subTest(case=case.name):
                d = case / 'source'
                launcher = (d / 'MainKratos.py').read_text()
                ast.parse(launcher)
                launchers.add(launcher)
                p = json.loads((d / 'ProjectParameters.json').read_text())
                s = p['solver_settings']
                self.assertEqual(s['domain_size'], 3)
                self.assertTrue(s['rotation_dofs'])
                self.assertTrue(s['compute_reactions'])
                self.assertEqual(s['analysis_type'], 'non_linear')
                mesh = (d / (s['model_import_settings']['input_filename'] + '.mdpa')).read_text()
                blocks = mesh.splitlines()
                node_lines = blocks[blocks.index('Begin Nodes')+1:blocks.index('End Nodes')]
                nodes = {int(line.split()[0]) for line in node_lines}
                self.assertEqual(nodes, {1, 2, 3, 4})
                begin = next(i for i, line in enumerate(blocks) if line.startswith('Begin Elements '))
                element_lines = blocks[begin+1:blocks.index('End Elements')]
                for line in element_lines:
                    values = list(map(int, line.split()))
                    self.assertEqual(values[1], 1)
                    self.assertTrue(set(values[2:]) <= nodes)
                material = json.loads((d / s['material_import_settings']['materials_filename']).read_text())['properties'][0]
                self.assertEqual(material['model_part_name'], 'Structure.Shell')
                self.assertEqual(material['properties_id'], 1)
                self.assertIn('Begin SubModelPart Shell', mesh)
                if 'MITC' in blocks[begin]:
                    self.assertEqual(len(element_lines), 1)
                    self.assertEqual(material['Material']['constitutive_law']['name'], 'ThicknessIntegratedIsotropicConstitutiveLaw')
                    self.assertEqual(material['sub_properties'][0]['Material']['constitutive_law']['name'], 'PlaneStressJ2ProjectedLaw')
                else:
                    self.assertEqual(len(element_lines), 2)
                    self.assertIn(material['Material']['constitutive_law']['name'], {'PlaneStressJ2ElastoPlasticLaw','PlaneStressJ2ProjectedLaw','NormalElasticNoTensionPlaneStressLaw'})
                for process in p['processes']['constraints_process_list']:
                    self.assertEqual(process['Parameters']['model_part_name'], 'Structure.AllNodes')
                    self.assertIn('Begin SubModelPart AllNodes', mesh)
                    self.assertEqual(process['Parameters']['constrained'], [True]*3)
                self.assertNotIn('from tests', launcher)
                self.assertNotIn('from examples', launcher)
        self.assertEqual(len(launchers), 1)


if __name__ == '__main__':
    unittest.main()
