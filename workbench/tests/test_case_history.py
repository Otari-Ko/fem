# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3"]
# ///

from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from project import (apply_boundary_conditions, case_revisions, create_project, edit_active_mesh, mesh_data,
                     project_state, replace_input, save_case, undo_case)


class CaseHistoryTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.project = create_project(scratch.name, 'history')
        replace_input(self.project, 'generate_cad_mesh', {
            'steps': [{'op': 'box', 'id': 'body', 'origin': [0, 0, 0], 'size': [1, 1, 1]}], 'mesh_size': 1,
        })

    def test_multiple_undos_and_explicit_restore_keep_original_files(self):
        initial = project_state(self.project)
        apply_boundary_conditions(self.project, initial['revision'], [
            {'kind': 'dirichlet', 'group': 'xmin', 'fix': ['x', 'y', 'z'], 'value': 0},
        ], {}, 'append')
        coarse = project_state(self.project)
        edit_active_mesh(self.project, coarse['revision'], 'subdivide', {})
        fine = project_state(self.project)
        history = case_revisions(self.project)
        self.assertEqual(history['last_action'], 'subdivide_mesh')
        self.assertEqual(history['revisions'][0]['action'], 'apply_boundary_conditions')
        self.assertEqual(history['revisions'][0]['changed'], ['boundary_conditions'])
        self.assertEqual(mesh_data(self.project, fine)['elements'], 8 * mesh_data(self.project, coarse)['elements'])

        result = undo_case(self.project, fine['revision'])
        self.assertEqual(result['restored_revision'], coarse['revision'])
        self.assertEqual(project_state(self.project)['case'], coarse['case'])
        self.assertEqual(project_state(self.project)['mesh'], coarse['mesh'])
        result = undo_case(self.project, result['revision'])
        self.assertEqual(project_state(self.project)['case'], initial['case'])
        result = undo_case(self.project, result['revision'], fine['revision'])
        self.assertEqual(result['restored_revision'], fine['revision'])
        self.assertEqual(project_state(self.project)['case'], fine['case'])
        self.assertTrue((self.project / coarse['mesh']).is_file())
        self.assertTrue((self.project / fine['mesh']).is_file())

    def test_unsupported_pressure_profile_leaves_case_and_history_untouched(self):
        initial = project_state(self.project)
        history = case_revisions(self.project)
        with self.assertRaises(ValueError):
            apply_boundary_conditions(self.project, initial['revision'], [
                {'kind': 'pressure', 'group': 'xmax', 'value': 5,
                 'coordinate_scale': {'axis': 'y', 'origin': 0, 'length': 1}},
            ], {}, 'append')
        self.assertEqual(project_state(self.project), initial)
        self.assertEqual(case_revisions(self.project), history)

    def test_paraview_interval_uses_only_the_output_section(self):
        state = project_state(self.project)
        original = state['case']
        for interval in (100, 1_000):
            case = {**original, 'output': {**original['output'], 'every_n_steps': interval}}
            save_case(self.project, case, state['revision'])
            state = project_state(self.project)
            self.assertEqual(state['case'], case)
            self.assertEqual(state['_history']['changed'], ['output'])

        for interval in (0, 1.5, True, 2_147_483_648):
            with self.subTest(interval=interval):
                case = {**original, 'output': {**original['output'], 'every_n_steps': interval}}
                with self.assertRaises(ValueError):
                    save_case(self.project, case, state['revision'])
                self.assertEqual(project_state(self.project), state)

    def test_append_keeps_one_copy_of_repeated_displacement_and_keeps_pressure_loads(self):
        state = project_state(self.project)
        held = {'kind': 'dirichlet', 'group': 'xmin', 'fix': ['x'], 'value': 0}
        first = apply_boundary_conditions(self.project, state['revision'], [held], {}, 'append')
        new = {**held, 'group': 'xmax', 'value': 0.01}
        pressure = {'kind': 'pressure', 'group': 'zmax', 'value': 2}
        replay = {**held, 'value': 0.0, 'amplitude': ''}
        second = apply_boundary_conditions(self.project, first['revision'],
                                           [replay, new, new, pressure, pressure], {}, 'append')
        self.assertEqual(second['boundary_conditions']['boundary'], [held, new, pressure, pressure])
        before = project_state(self.project)
        with self.assertRaises(ValueError):
            apply_boundary_conditions(self.project, second['revision'], [{**held, 'value': False}], {}, 'append')
        self.assertEqual(project_state(self.project), before)

    def test_stale_revision_or_missing_asset_leaves_current_case_untouched(self):
        initial = project_state(self.project)
        edit_active_mesh(self.project, initial['revision'], 'subdivide', {})
        current = project_state(self.project)
        with self.assertRaises(ValueError):
            undo_case(self.project, initial['revision'])
        (self.project / initial['mesh']).unlink()
        with self.assertRaises(ValueError):
            undo_case(self.project, current['revision'])
        self.assertEqual(project_state(self.project), current)

    def test_compatible_conditions_edit_together_with_sum(self):
        state = project_state(self.project)
        end = state['case']['time']['t_end']
        on_x = {'kind': 'dirichlet', 'group': 'xmax', 'fix': ['x'], 'value': 0.01, 'amplitude': 'base'}
        on_y = {**on_x, 'group': 'ymax'}
        first = apply_boundary_conditions(self.project, state['revision'], [on_x, on_y], {
            'base': {'type': 'constant', 'value': 1},
            'pulse': {'type': 'table', 'points': [[0, 0], [end / 2, 1], [end, 0]]},
        }, 'replace')
        before = project_state(self.project)
        combined = {'blend': {'type': 'sum', 'curves': ['base', 'pulse']}}
        with self.assertRaisesRegex(ValueError, 'разные UX'):
            apply_boundary_conditions(self.project, first['revision'], [{**on_x, 'amplitude': 'blend'}],
                                      combined, 'append', replace_ids=[1])
        self.assertEqual(project_state(self.project), before)

        replacements = [{**entry, 'amplitude': 'blend'} for entry in (on_x, on_y)]
        result = apply_boundary_conditions(self.project, first['revision'], replacements,
                                           combined, 'append', replace_ids=[1, 2])
        self.assertEqual(result['revision'], first['revision'] + 1)
        self.assertEqual(result['boundary_conditions']['boundary'], replacements)
        self.assertEqual(result['boundary_conditions']['amplitudes']['blend'], combined['blend'])

        before = project_state(self.project)
        with self.assertRaisesRegex(ValueError, 'Циклическая'):
            apply_boundary_conditions(self.project, result['revision'], [], {
                'cycle': {'type': 'sum', 'curves': ['blend', 'cycle']},
            }, 'append')
        self.assertEqual(project_state(self.project), before)


if __name__ == '__main__':
    unittest.main()
