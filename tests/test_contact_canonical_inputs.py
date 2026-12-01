"""Static checks of the canonical contact gallery; no native Kratos required."""
import ast
import json
from pathlib import Path
import unittest

GALLERY = Path(__file__).resolve().parents[1] / "examples/contact_structural_mechanics/validation"
EXPECTED = {"normal_full_overlap": 100., "normal_partial_overlap": 50., "normal_no_overlap": 0., "friction_cycle": 100., "normal_free_dofs": 100.}


def read_case(case):
    d = GALLERY / case / "source"
    pp = json.loads((d / "ProjectParameters.json").read_text())
    materials = json.loads((d / "StructuralMaterials.json").read_text())["properties"]
    mesh = (d / "Mesh.mdpa").read_text().splitlines()
    nodes = {int(row.split()[0]): tuple(map(float, row.split()[1:])) for row in mesh[mesh.index("Begin Nodes")+1:mesh.index("End Nodes")]}
    i = next(i for i, line in enumerate(mesh) if line.startswith("Begin Elements "))
    elements = {int(row.split()[0]): tuple(map(int, row.split()[1:])) for row in mesh[i+1:mesh.index("End Elements")]}
    return d, pp, materials, nodes, elements


class TestContactCanonicalInputs(unittest.TestCase):
    def test_gallery(self):
        self.assertEqual({p.name for p in GALLERY.iterdir()}, set(EXPECTED) | {"stock_shell_contact"})
        launchers = set()
        for case, area in EXPECTED.items():
            with self.subTest(case=case):
                d, pp, mats, nodes, els = read_case(case)
                launcher = (d / "MainKratos.py").read_text()
                ast.parse(launcher); launchers.add(launcher)
                self.assertIn("StructuralMechanicsAnalysis(KM.Model(), parameters).Run()", launcher)
                self.assertNotIn("CreateNew", launcher)
                self.assertEqual(len(nodes), 8)
                self.assertTrue(pp["solver_settings"]["rotation_dofs"])
                self.assertTrue(pp["solver_settings"]["compute_reactions"])
                self.assertFalse(pp["solver_settings"]["move_mesh_flag"])
                self.assertEqual(pp["solver_settings"]["computing_sub_model_part_name"], "")
                master = {i for i, data in els.items() if data[0] == 1}
                slave = {i for i, data in els.items() if data[0] == 2}
                pairs = pp["processes"]["auxiliar_process_list"][0]["Parameters"]["pairs"]
                self.assertEqual({tuple(pair) for pair in pairs}, {(s,m) for s in slave for m in master})
                self.assertEqual(len(pairs), len(master)*len(slave))
                self.assertEqual(mats[2]["properties_id"], 3)
                self.assertEqual(mats[2]["model_part_name"], "Structure.ContactProperties")
                # Independent rectangle overlap reference, not derived from mortar weights.
                a = [nodes[i] for i in range(1,5)]; b = [nodes[i] for i in range(5,9)]
                lengths = [max(0., min(max(x[k] for x in a), max(x[k] for x in b)) - max(min(x[k] for x in a), min(x[k] for x in b))) for k in (0,1)]
                self.assertAlmostEqual(lengths[0]*lengths[1], area)
                if case == "normal_free_dofs":
                    self.assertEqual(pp["processes"]["constraints_process_list"][-1]["Parameters"]["constrained"], [True,True,False])
                    self.assertEqual(pp["processes"]["loads_process_list"][0]["Parameters"]["variable_name"], "POINT_LOAD")
                self.assertEqual(pp["output_processes"]["vtk_output"][0]["Parameters"]["model_part_name"], "Structure.Shells")
        self.assertEqual(len(launchers), 1)


if __name__ == "__main__":
    unittest.main()
