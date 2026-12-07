from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from mesh_edits import _centers_and_volumes, _read, _topology, _verify_repartition
from project import create_project, grain_orientations, project_state
from server import Service


class GrainConfigurationsTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.project = create_project(scratch.name, 'ensemble')
        self.service = Service('test')
        self.addCleanup(self.service.server_close)
        self.call('prepare_voxel_shear_patch', revision=0, size=1, divisions=5, after_layers=[1, 3], layer_axis='x')
        state = project_state(self.project)
        self.call('set_material_rotations', revision=state['revision'], axis='z',
                  angles_deg={'grain_0001': 0, 'grain_0002': 15, 'grain_0003': 30})
        self.baseline = project_state(self.project)

    def call(self, action, **args):
        return self.service.dispatch(action, {'project': str(self.project), **args}, self.service.token)

    def generate(self, **args):
        values = {'revision': self.baseline['revision'], 'count': 2, 'grain_count': 3,
                  'seed': 17, 'prefix': 'Sample', **args}
        result = self.call('generate_grain_configurations', **values)
        return result, result['items'][1:]

    def test_generate_switch_and_apply_shared_surface_rename(self):
        series, items = self.generate()
        stored = project_state(self.project)
        self.assertEqual(stored['case'], self.baseline['case'])
        source = _read(self.project / self.baseline['mesh'])
        names = sorted(set(source.groups))
        angles = grain_orientations(self.project, self.baseline['case'], names)
        layouts = []
        for item in stored['grain_configurations']['items'][1:]:
            mesh = _read(self.project / item['mesh'])
            _verify_repartition(source, mesh)
            self.assertEqual(len(set(mesh.groups)), 3)
            self.assertEqual(grain_orientations(self.project, {'materials': item['materials']}, names), angles)
            layouts.append(mesh.groups)
        self.assertFalse(np.array_equal(*layouts))
        revision = series['revision']
        selected = self.call('select_grain_configuration', revision=revision, configuration_id=items[0]['id'])
        renamed = self.call('rename_surface_group', revision=selected['revision'], group='right', name='loaded_right')
        reference = project_state(self.project)
        target = self.call('select_grain_configuration', revision=renamed['revision'], configuration_id=items[1]['id'])
        self.assertEqual(target['active'], items[1]['id'])
        current = project_state(self.project)
        for key in ('boundary_conditions', 'time', 'output', 'probes'):
            self.assertEqual(current['case'][key], reference['case'][key])
        updated = _read(self.project / current['mesh'])
        _verify_repartition(_read(self.project / reference['mesh']), updated)
        np.testing.assert_array_equal(updated.groups, layouts[1])
        self.assertTrue(self.call('validate')['valid'])

    def test_rejected_duplicate_is_atomic_and_removal_can_be_undone(self):
        series, items = self.generate()
        before = project_state(self.project)
        inputs = set((self.project / 'inputs').iterdir())
        with self.assertRaisesRegex(ValueError, 'Sample 17'):
            self.generate(revision=series['revision'])
        self.assertEqual(project_state(self.project), before)
        self.assertEqual(set((self.project / 'inputs').iterdir()), inputs)
        deleted = self.call('remove_grain_configuration', revision=series['revision'], configuration_id=items[0]['id'])
        self.assertEqual(len(deleted['items']), 2)
        self.call('undo_case', revision=deleted['revision'])
        self.assertEqual(project_state(self.project)['grain_configurations'], before['grain_configurations'])

    def test_orientation_changes_are_local_and_survive_switching(self):
        series, items = self.generate()
        selected = self.call('select_grain_configuration', revision=series['revision'], configuration_id=items[0]['id'])
        state = project_state(self.project)
        name = next(iter(state['case']['materials']))
        self.call('set_material_orientation', revision=selected['revision'], material=name,
                  orientation={'type': 'euler_bunge', 'angles': [0.1, 0, 0]})
        changed = project_state(self.project)
        other = self.call('select_grain_configuration', revision=changed['revision'], configuration_id=items[1]['id'])
        self.assertNotEqual(project_state(self.project)['case']['materials'], changed['case']['materials'])
        self.call('select_grain_configuration', revision=other['revision'], configuration_id=items[0]['id'])
        self.assertEqual(project_state(self.project)['case']['materials'], changed['case']['materials'])

    def test_advanced_size_and_monocrystallinity_targets(self):
        revision = self.baseline['revision']
        source = _read(self.project / self.baseline['mesh'])
        for mono, expected_count in ((0, 20), (0.7, 7), (1, 1)):
            result, _ = self.generate(revision=revision, count=1, grain_count=None, prefix=f'Mean {mono}',
                                      distribution={'mode': 'mean_size', 'monocrystallinity': mono,
                                                    'mean_grain_fraction': 0.05})
            revision = result['revision']
            item = result['items'][-1]
            self.assertEqual(item['grain_count'], expected_count)
            saved = project_state(self.project)['grain_configurations']['items'][-1]
            edited = _read(self.project / saved['mesh'])
            _verify_repartition(source, edited)
            self.assertEqual(len(set(edited.groups)), expected_count)
            if mono == 1:
                self.assertEqual(item['microstructure']['largest_grain_fraction'], 1.0)
            elif mono == 0.7:
                self.assertAlmostEqual(item['microstructure']['largest_grain_fraction'], 0.715, delta=0.02)

    def test_exact_total_count_with_monocrystallinity(self):
        result, _ = self.generate(count=1, grain_count=None, distribution={
            'mode': 'mean_size', 'grain_count': 10, 'monocrystallinity': 0.6,
        })
        saved = project_state(self.project)
        item = saved['grain_configurations']['items'][-1]
        source, edited = (_read(self.project / row['mesh']) for row in (self.baseline, item))
        _verify_repartition(source, edited)
        self.assertEqual(len(set(edited.groups)), 10)
        measured = result['items'][-1]['microstructure']
        self.assertEqual(measured['large_grains'], 1)
        self.assertEqual(measured['settings']['grain_count'], 10)
        self.assertAlmostEqual(measured['largest_grain_fraction'], 0.64, delta=0.016)
        self.assertEqual(saved['case'], self.baseline['case'])

    def test_exact_count_and_single_crystal_must_agree(self):
        with self.assertRaisesRegex(ValueError, '100%'):
            self.generate(count=1, grain_count=None, distribution={
                'mode': 'mean_size', 'grain_count': 3, 'monocrystallinity': 1,
            })
        self.assertEqual(project_state(self.project), self.baseline)

    def test_bimodal_counts_and_measured_volume_on_same_mesh(self):
        distribution = {'mode': 'bimodal', 'large_grains': 3, 'small_grains': 27, 'large_volume_fraction': 0.6}
        result, _ = self.generate(count=2, grain_count=None, distribution=distribution)
        persisted = project_state(self.project)
        self.assertEqual(persisted['case'], self.baseline['case'])
        source = _read(self.project / self.baseline['mesh'])
        _, volumes = _centers_and_volumes(source)
        _, neighbors = _topology(source.connectivity)
        for item, public in zip(persisted['grain_configurations']['items'][1:], result['items'][1:]):
            mesh = _read(self.project / item['mesh'])
            _verify_repartition(source, mesh)
            groups = sorted(set(mesh.groups))
            self.assertEqual(len(groups), 30)
            grain_volumes = []
            for group in groups:
                cells = set(np.flatnonzero(mesh.groups == group))
                grain_volumes.append(volumes[list(cells)].sum())
                visit = [cells.pop()]
                for cell in visit:
                    for neighbor in neighbors[cell]:
                        if neighbor in cells:
                            cells.remove(neighbor)
                            visit.append(neighbor)
                self.assertFalse(cells, f'{group} is disconnected')
            self.assertGreater(min(grain_volumes[:3]), max(grain_volumes[3:]))
            measured = sum(grain_volumes[:3]) / volumes.sum()
            self.assertAlmostEqual(measured, 0.6, delta=0.025)
            self.assertAlmostEqual(public['microstructure']['large_volume_fraction'], measured)
            self.assertEqual(public['microstructure']['large_grains'], 3)

    def test_advanced_distribution_cannot_request_more_grains_than_elements(self):
        with self.assertRaisesRegex(ValueError, 'requires more elements|требуется больше элементов'):
            self.generate(grain_count=None, distribution={'mode': 'bimodal', 'large_grains': 3, 'small_grains': 125})
        self.assertEqual(project_state(self.project), self.baseline)


if __name__ == '__main__':
    unittest.main()
