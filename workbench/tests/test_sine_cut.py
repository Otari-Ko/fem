# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3"]
# ///

from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from project import create_project, edit_active_mesh, project_state, replace_input, save_case, validate_case


class SineCutTest(unittest.TestCase):
    def test_cut_previews_and_atomically_reassigns_references(self):
        with tempfile.TemporaryDirectory() as scratch:
            project = create_project(scratch, 'sine-cut')
            replace_input(project, 'cube', {'size': 10, 'divisions': 4})
            state = project_state(project)
            case = state['case']
            case['boundary_conditions']['boundary'] = [{'kind': 'dirichlet', 'group': 'zmax', 'fix': ['z'], 'value': 0}]
            case['probes'] = {'csv': 'probes.csv', 'every_n_steps': 1, 'fields': [
                {'name': 'top_z', 'type': 'displacement', 'node_set': 'zmax', 'component': 2},
            ]}
            save_case(project, case, state['revision'])
            before = project_state(project)
            inputs = set((project / 'inputs').iterdir())
            args = (project, before['revision'], 'cut', {
                'axis': 'z', 'along': 'x', 'at': 6, 'amplitude': 1.6, 'wavelength': 10, 'group': 'wave_top',
            })

            preview = edit_active_mesh(*args, preview=True)
            self.assertFalse(preview['applied'])
            self.assertEqual(preview['elements'], 40)
            self.assertEqual(preview['affected_references'], [
                {'kind': 'boundary_condition', 'index': 1, 'group': 'zmax', 'condition': 'dirichlet'},
                {'kind': 'probe', 'index': 1, 'group': 'zmax', 'name': 'top_z'},
            ])
            with self.assertRaisesRegex(ValueError, 'zmax'):
                edit_active_mesh(*args)
            with self.assertRaises(ValueError):
                edit_active_mesh(*args, reassign_references={'zmax': 'nonexistent'})
            self.assertEqual(project_state(project), before)
            self.assertEqual(set((project / 'inputs').iterdir()), inputs)

            cut = edit_active_mesh(*args, reassign_references={'zmax': 'wave_top'})
            self.assertTrue(cut['applied'])
            self.assertIn('wave_top', cut['boundary_groups'])
            self.assertEqual(cut['revision'], before['revision'] + 1)
            current = project_state(project)['case']
            self.assertEqual(current['probes']['fields'][0]['node_set'], 'wave_top')
            self.assertEqual(current['boundary_conditions']['boundary'][0]['group'], 'wave_top')
            self.assertTrue(validate_case(project)['valid'])


if __name__ == '__main__':
    unittest.main()
