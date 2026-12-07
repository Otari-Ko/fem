from pathlib import Path
import sys
import tempfile
import unittest

import gmsh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from mesh import gmsh_model
from boundary_validation import BOUNDARY_BATCH
from project import (apply_boundary_conditions, create_project, edit_active_mesh, mesh_data,
                     inspect_boundary_groups, project_state, read_json, refine_cad_mesh, rename_surface_groups,
                     replace_input, save_case, surface_catalog, undo_case, validate_case, write_json)


def mesh_contents(path):
    with gmsh_model(path):
        tags, coords, _ = gmsh.model.mesh.getNodes()
        nodes = dict(zip(tags.tolist(), map(tuple, coords.reshape(-1, 3).tolist())))
        volume = {}
        for _, tag in gmsh.model.getEntities(3):
            ids, connectivity = gmsh.model.mesh.getElementsByType(5, tag)
            volume.update(zip(ids.tolist(), map(tuple, connectivity.reshape(-1, 8).tolist())))
        faces = {}
        for _, group in gmsh.model.getPhysicalGroups(2):
            name = gmsh.model.getPhysicalName(2, group)
            faces[name] = set()
            for entity in gmsh.model.getEntitiesForPhysicalGroup(2, group):
                ids, _ = gmsh.model.mesh.getElementsByType(3, entity)
                faces[name].update(ids.tolist())
        return nodes, volume, faces


class SurfacePartitionTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def cube(self):
        project = create_project(self.root, 'cube')
        replace_input(project, 'prepare_voxel_shear_patch', {
            'revision': 0, 'size': 1, 'divisions': 10, 'after_layers': [3, 7], 'layer_axis': 'x',
        })
        return project

    def test_cross_preserves_original_mesh_and_supports_independent_pressures(self):
        project = self.cube()
        state = project_state(project)
        state['case']['probes']['fields'].append({'type': 'displacement', 'node_set': 'ymax', 'component': 0, 'name': 'u_top'})
        # A saved condition on the original group must retain the whole face.
        state['case']['boundary_conditions']['boundary'].append({'kind': 'pressure', 'group': 'ymax', 'value': 1})
        save_case(project, state['case'], state['revision'])
        before = project_state(project)
        spec = {'group': 'ymax', 'pattern': {'kind': 'grid'}}
        preview = edit_active_mesh(project, before['revision'], 'split_surface', spec, preview=True)
        self.assertEqual(preview['crossing_facets'], 0)
        self.assertEqual([(part['facets'], part['area']) for part in preview['parts']], [(25, .25)] * 4)
        self.assertNotIn('ymax', preview['boundary_groups'])
        self.assertEqual(project_state(project), before)
        applied = edit_active_mesh(project, before['revision'], 'split_surface', spec)
        after = project_state(project)
        old_nodes, old_cells, old_faces = mesh_contents(project / before['mesh'])
        new_nodes, new_cells, new_faces = mesh_contents(project / after['mesh'])
        self.assertEqual((new_nodes, new_cells), (old_nodes, old_cells))
        self.assertEqual({name: new_faces[name] for name in old_faces}, old_faces)
        parts = [new_faces[part['name']] for part in applied['parts']]
        self.assertEqual(sum(map(len, parts)), len(set.union(*parts)))
        self.assertEqual(set.union(*parts), old_faces['ymax'])
        catalog = surface_catalog(project, after, mesh_data(project, after))
        self.assertEqual(catalog['surface_partitions'], {'ymax': ['ymax_1', 'ymax_2', 'ymax_3', 'ymax_4']})
        self.assertNotIn('ymax', {group['name'] for group in catalog['groups']})
        for key in ('materials', 'boundary_conditions', 'probes', 'time', 'output'):
            self.assertEqual(after['case'][key], before['case'][key])
        apply_boundary_conditions(project, after['revision'], [
            {'kind': 'pressure', 'group': 'ymax_1', 'value': 2},
            {'kind': 'pressure', 'group': 'ymax_4', 'value': 3},
        ], {}, 'append')
        self.assertTrue(validate_case(project)['valid'])

    def test_multi_face_conditions_are_atomic_and_compatible_with_single_face_json(self):
        project = self.cube()
        first = edit_active_mesh(project, 1, 'split_surface', {'group': 'ymax', 'pattern': {'kind': 'grid'}})
        with self.assertRaises(ValueError):
            edit_active_mesh(project, first['revision'], 'split_surface', {'group': 'ymax', 'pattern': {'kind': 'grid'}})
        second = edit_active_mesh(project, first['revision'], 'split_surface', {
            'group': 'ymax_1', 'pattern': {'kind': 'cuts', 'axis': 'x', 'positions': [.2]},
        })
        before = project_state(project)
        self.assertEqual(surface_catalog(project, before, mesh_data(project))['surface_partitions']['ymax_1'],
                         ['ymax_1_1', 'ymax_1_2'])
        for targets in ([], ['ymax_2', 'missing'], ['ymax', 'ymax_2']):
            with self.assertRaises(ValueError):
                apply_boundary_conditions(project, second['revision'], [
                    {'kind': 'pressure', 'groups': targets, 'value': 2},
                ], {}, 'append')
            self.assertEqual(project_state(project), before)

        pressure = {'kind': 'pressure', 'value': 2, 'amplitude': 'shear'}
        result = apply_boundary_conditions(project, second['revision'], [
            {**pressure, 'groups': ['ymax_2', 'ymax_1_1', 'ymax_2']},
        ], {}, 'append')
        original = before['case']['boundary_conditions']['boundary']
        def plain(rows):
            return [{key: value for key, value in row.items() if key != BOUNDARY_BATCH} for row in rows]
        self.assertEqual(plain(result['boundary_conditions']['boundary']),
                         plain(original) + [{**pressure, 'group': 'ymax_2'}, {**pressure, 'group': 'ymax_1_1'}])
        self.assertEqual(result['boundary_conditions']['boundary'][:-2], original)
        self.assertEqual(result['boundary_groups'][-1]['groups'], ['ymax_2', 'ymax_1_1'])
        updated = apply_boundary_conditions(project, result['revision'], [
            {**pressure, 'groups': ['ymax_3', 'ymax_4'], 'value': 3},
        ], {}, 'append', replace_ids=[result['boundary_groups'][-1]['id']])
        self.assertEqual(updated['revision'], result['revision'] + 1)
        self.assertEqual(plain(updated['boundary_conditions']['boundary']), plain(original) + [
            {**pressure, 'group': 'ymax_3', 'value': 3}, {**pressure, 'group': 'ymax_4', 'value': 3},
        ])

    def test_legacy_grouped_displacement_recovers_and_edits_atomically(self):
        project = self.cube()
        split = edit_active_mesh(project, 1, 'split_surface', {'group': 'ymax', 'pattern': {'kind': 'grid'}})
        anchor = {'kind': 'dirichlet', 'group': 'ymin', 'fix': ['x', 'y', 'z'], 'value': 0}
        anchor_result = apply_boundary_conditions(project, split['revision'], [anchor], {}, 'replace')
        ramp = {'kind': 'dirichlet', 'fix': ['x'], 'amplitude': 'shear', 'value': .3}
        batch_result = apply_boundary_conditions(project, anchor_result['revision'], [
            {**ramp, 'group': 'ymax_4'}, {**ramp, 'group': 'ymax_1'},
        ], {}, 'append')
        self.assertEqual(len(batch_result['boundary_groups']), 3)
        # Reproduce projects saved before batches were tracked explicitly.
        for path in (project / 'project.json', project / 'history' / f"{anchor_result['revision']}.json"):
            legacy = read_json(path)
            legacy.pop('_boundary_grouping')
            write_json(path, legacy)
        original_on_disk = (project / 'project.json').read_bytes()
        old = project_state(project)
        anchor_row, group = inspect_boundary_groups(old)
        self.assertEqual(group['groups'], ['ymax_4', 'ymax_1'])
        self.assertEqual((project / 'project.json').read_bytes(), original_on_disk)

        with self.assertRaises(ValueError):
            apply_boundary_conditions(project, old['revision'], [{**ramp, 'groups': ['ymax_1', 'ymin'], 'value': .05}],
                                      {}, 'append', replace_ids=[group['id']])
        self.assertEqual((project / 'project.json').read_bytes(), original_on_disk)
        updated = apply_boundary_conditions(project, old['revision'], [
            {**ramp, 'group': name, 'value': .05} for name in group['groups']
        ],
                                            {}, 'append', replace_ids=[group['id']])
        self.assertEqual(updated['revision'], old['revision'] + 1)
        self.assertEqual(updated['boundary_groups'], [anchor_row, {**group, 'condition': {**ramp, 'value': .05}}])
        removed = apply_boundary_conditions(project, updated['revision'], [], {}, 'append', replace_ids=[group['id']])
        self.assertEqual(removed['boundary_groups'], [anchor_row])
        undo_case(project, removed['revision'])
        self.assertEqual(inspect_boundary_groups(project_state(project)), updated['boundary_groups'])

    def test_circle_and_undo(self):
        project = self.cube()
        initial = project_state(project)
        result = edit_active_mesh(project, initial['revision'], 'split_surface', {
            'group': 'zmax', 'pattern': {'kind': 'circle', 'axes': ['x', 'y'], 'center': [.5, .5], 'radius': .3},
            'names': ['disk', 'rest'],
        })
        self.assertEqual([(part['name'], part['facets']) for part in result['parts']], [('disk', 32), ('rest', 68)])
        undo_case(project, result['revision'])
        restored = project_state(project)
        self.assertEqual(restored['case'], initial['case'])
        self.assertEqual(surface_catalog(project, restored, mesh_data(project, restored))['surface_partitions'], {})

    def test_invalid_partition_is_atomic(self):
        project = self.cube()
        before = project_state(project)
        spec = {'group': 'ymax', 'pattern': {'kind': 'cuts', 'axis': 'x', 'positions': [.01]}}
        with self.assertRaises(ValueError):
            edit_active_mesh(project, before['revision'], 'split_surface', spec)
        with self.assertRaises(ValueError):
            edit_active_mesh(project, before['revision'] - 1, 'split_surface', spec)
        self.assertEqual(project_state(project), before)

    def test_renamed_child_survives_cad_remesh(self):
        project = create_project(self.root, 'cad')
        replace_input(project, 'generate_cad_mesh', {
            'mesh_size': .35, 'steps': [{'op': 'box', 'id': 'shape', 'origin': [0, 0, 0], 'size': [1, 1, 1]}],
        })
        initial = project_state(project)
        edit = edit_active_mesh(project, initial['revision'], 'split_surface', {
            'group': 'zmax', 'pattern': {'kind': 'grid'},
        })
        renamed = rename_surface_groups(project, {'zmax_1': 'load_patch'}, edit['revision'])
        refine_cad_mesh(project, None, renamed['revision'], .26)
        names = {group['name'] for group in mesh_data(project)['groups']}
        self.assertTrue({'load_patch', 'zmax_2', 'zmax_3', 'zmax_4', 'zmax'} <= names)
        self.assertTrue(validate_case(project)['valid'])


if __name__ == '__main__':
    unittest.main()
