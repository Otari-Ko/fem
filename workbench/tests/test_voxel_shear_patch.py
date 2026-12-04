# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3", "pyyaml==6.0.3"]
# ///

from pathlib import Path
from math import radians
import sys
import tempfile
import unittest
from unittest.mock import patch

import gmsh
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from mesh import gmsh_model
from mesh_edits import _read, _topology
from agent import ChatTurn, TURNS
from project import VOXEL_PATCH_FACES, create_project, grain_orientations, mesh_dimensions, project_state, replace_input, write_json
from project_mcp import prepare_voxel_shear_patch
from server import Service


class VoxelShearPatchTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.project = create_project(scratch.name, 'voxel-patch')
        self.service = Service('test')
        self.addCleanup(self.service.server_close)
        with patch('project.load_settings', return_value={'gmsh': 'gmsh'}):
            self.prepared = self.prepare(0, [3, 7])

    def call(self, action, **args):
        return self.service.dispatch(action, {'project': str(self.project), **args},
                                     self.service.agent_token(self.project))

    def prepare(self, revision, cuts):
        return self.call('prepare_voxel_shear_patch', revision=revision, size=1, divisions=10,
                         after_layers=cuts, layer_axis='x')

    def test_patch_geometry_and_boundary_on_the_same_mesh(self):
        self.assertEqual(self.prepared['elements'], 1000)
        self.assertEqual(self.prepared['nodes'], 1331)
        self.assertEqual([row['elements'] for row in self.prepared['regions']], [300, 400, 300])
        state = project_state(self.project)
        self.assertEqual(list(state['case']['materials']), ['grain_0001', 'grain_0002', 'grain_0003'])
        self.assertTrue(self.call('validate')['valid'])
        extents = mesh_dimensions(self.project)
        for field in ('min', 'median', 'max'):
            self.assertAlmostEqual(extents['element_edge_lengths'][field], 0.1)
        with gmsh_model(Path(self.prepared['mesh_path'])):
            nodes, values, _ = gmsh.model.mesh.getNodes()
            points = values.reshape(-1, 3)
            self.assertTrue(np.allclose(points / 0.1, np.rint(points / 0.1)))
            groups = {gmsh.model.getPhysicalName(dim, tag): set(gmsh.model.mesh.getNodesForPhysicalGroup(dim, tag)[0])
                      for dim, tag in gmsh.model.getPhysicalGroups(2)}
            self.assertEqual(groups['left'], set(nodes[np.isclose(points[:, 0], 0)]))
            self.assertEqual(groups['right'], set(nodes[np.isclose(points[:, 0], 1)]))
            outer = (np.isclose(points, 0) | np.isclose(points, 1)).any(axis=1)
            self.assertEqual(set(groups), set(VOXEL_PATCH_FACES))
            covered = set.union(*groups.values())
            self.assertEqual(covered, set(nodes[outer]))
            self.assertEqual(len(covered), 602)
        loads = self.call('inspect_case')['boundary_groups']
        self.assertEqual(len(loads), 2)
        for load in loads:
            self.assertEqual(set(load['groups']), set(VOXEL_PATCH_FACES))
        self.assertEqual(loads[1]['condition']['amplitude'], 'shear')
        with self.assertRaises(ValueError):
            self.prepare(0, [3, 7])
        self.assertEqual(project_state(self.project), state)

    def test_duplicate_surface_removal_keeps_mesh_and_protects_references(self):
        state = project_state(self.project)
        fixture = self.project / 'legacy.msh'
        with gmsh_model(self.project / state['mesh']):
            faces = [tag for _, tag in gmsh.model.getEntities(2)]
            gmsh.model.addPhysicalGroup(2, faces, name='shear_boundary')
            gmsh.option.setNumber('Mesh.MshFileVersion', 4.1)
            gmsh.option.setNumber('Mesh.SaveAll', 1)
            gmsh.write(str(fixture))
        case = state['case']
        case['mesh']['path'] = fixture.name
        source = self.project / 'legacy.json'
        write_json(source, case)
        replace_input(self.project, 'import_case', {'path': str(source)})
        before = project_state(self.project)
        removable = self.call('inspect_case')['mesh']['removable_surface_groups']
        self.assertEqual(removable, {'shear_boundary': sorted(VOXEL_PATCH_FACES)})
        for name in ('left', 'missing'):
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.call('remove_duplicate_surface_group', revision=before['revision'], group=name)
        self.assertEqual(project_state(self.project), before)

        archived = self.project / before['mesh']
        result = self.call('remove_duplicate_surface_group', revision=before['revision'], group='shear_boundary')
        self.assertEqual(result['revision'], before['revision'] + 1)
        self.assertEqual(result['covered_by'], sorted(VOXEL_PATCH_FACES))
        after = project_state(self.project)
        data = (self.project / after['mesh']).read_bytes()
        self.assertEqual(data.split(b'$Nodes\n', 1)[1], archived.read_bytes().split(b'$Nodes\n', 1)[1])
        self.assertEqual(after['case'], {**before['case'], 'mesh': {**before['case']['mesh'], 'path': after['mesh']}})
        self.assertTrue(self.call('validate')['valid'])

        restored = self.call('undo_case', revision=after['revision'])
        self.assertEqual(project_state(self.project)['mesh'], before['mesh'])
        case['probes']['fields'].append({'type': 'reaction', 'name': 'whole_surface', 'node_set': 'shear_boundary', 'component': 0})
        case['mesh']['path'] = before['mesh']
        protected = self.call('save_case', case=case, revision=restored['revision'])
        self.assertEqual(self.call('inspect_case')['mesh']['removable_surface_groups'], {})
        with self.assertRaisesRegex(ValueError, 'используется'):
            self.call('remove_duplicate_surface_group', revision=protected['revision'], group='shear_boundary')
        self.assertEqual(project_state(self.project)['revision'], protected['revision'])

    def test_grain_generators_protect_the_active_voxel_mesh(self):
        before = project_state(self.project)
        inputs = set((self.project / 'inputs').iterdir())
        generators = {
            'generate_mesh': {'shape': 'polycrystal', 'length': 1, 'width': 1, 'height': 1, 'grains': 3},
            'generate_cad_mesh': {
                'steps': [{'op': 'box', 'id': 'cube', 'origin': [0, 0, 0], 'size': [1, 1, 1]}],
                'grains': {'count': 3, 'seed': 17},
            },
        }
        for action, recipe in generators.items():
            with self.subTest(action=action), self.assertRaisesRegex(ValueError, 'repartition_mesh_grains'):
                self.call(action, recipe=recipe)
        self.assertEqual(project_state(self.project), before)
        self.assertEqual(set((self.project / 'inputs').iterdir()), inputs)

    def test_repartition_is_in_place_and_has_the_requested_total(self):
        before = project_state(self.project)
        result = self.call('repartition_mesh_grains', revision=before['revision'], parameters={'count': 3, 'seed': 17})
        self.assertEqual(result['revision'], before['revision'] + 1)
        self.assertEqual(len(result['grains']), 3)
        for grain in result['grains']:
            self.assertAlmostEqual(grain['volume_fraction'], 1 / 3, delta=0.005)
        after = project_state(self.project)
        old, new = (_read(self.project / revision['mesh']) for revision in (before, after))
        np.testing.assert_array_equal(old.tags, new.tags)
        np.testing.assert_array_equal(old.connectivity, new.connectivity)
        self.assertEqual(dict(zip(old.node_tags, map(tuple, old.coordinates))),
                         dict(zip(new.node_tags, map(tuple, new.coordinates))))
        _, neighbors = _topology(new.connectivity)
        for name in set(new.groups):
            remaining = set(np.flatnonzero(new.groups == name))
            visited = [remaining.pop()]
            for index in visited:
                for neighbor in neighbors[index]:
                    if neighbor in remaining:
                        remaining.remove(neighbor)
                        visited.append(neighbor)
            self.assertFalse(remaining, name)
        for key in ('boundary_conditions', 'probes', 'time', 'output'):
            self.assertEqual(after['case'][key], before['case'][key])
        self.assertEqual(grain_orientations(self.project, after['case'], list(set(new.groups))),
                         grain_orientations(self.project, before['case'], list(set(old.groups))))
        self.assertTrue(self.call('validate')['valid'])

    def test_repartition_replaces_six_existing_grain_labels_with_three(self):
        before = project_state(self.project)
        extra = self.call('add_mesh_grains', revision=before['revision'], parameters={
            'count': 3, 'seed': 17, 'volume_fraction': .3333,
        })
        self.assertEqual(len(extra['grains']), 6)
        after_add = project_state(self.project)
        result = self.call('repartition_mesh_grains', revision=extra['revision'], parameters={'count': 3, 'seed': 17})
        self.assertEqual(sorted(grain['elements'] for grain in result['grains']), [332, 334, 334])
        after = project_state(self.project)
        info = self.call('inspect_case')['mesh']
        self.assertEqual((info['nodes'], info['elements']), (1331, 1000))
        self.assertEqual([g['name'] for g in info['groups'] if g['dimension'] == 3],
                         ['grain_0001', 'grain_0002', 'grain_0003'])
        for key in ('boundary_conditions', 'probes', 'time', 'output'):
            self.assertEqual(after['case'][key], after_add['case'][key])
        self.assertTrue(self.call('validate')['valid'])

    def test_analysis_uses_the_archived_materials_for_each_run(self):
        state = project_state(self.project)
        rotation = {'type': 'euler_bunge', 'angles': [0.25, 0, 0]}
        with self.assertRaises(ValueError):
            self.call('set_material_orientations', revision=state['revision'],
                      orientations={'grain_0002': rotation, 'missing': rotation})
        self.assertEqual(project_state(self.project), state)
        for run_id, case in (('a' * 32, state['case']), ('b' * 32, None)):
            if case is None:
                rotated = self.call('set_material_orientations', revision=state['revision'],
                                    orientations={'grain_0002': rotation, 'grain_0003': {**rotation, 'angles': [0.5, 0, 0]}})
                current = project_state(self.project)
                self.assertEqual(current['mesh'], state['mesh'])
                self.assertEqual(rotated['revision'], state['revision'] + 1)
                case = current['case']
            run = self.project / 'runs' / run_id
            run.mkdir()
            (run / 'run.log').touch()
            write_json(run / 'case.json', case)
            write_json(run / 'status.json', {'state': 'succeeded', 'pvd_path': 'result.pvd'})
            (run / 'result.pvd').write_text('<VTKFile><Collection><DataSet timestep="1.3" file="result.vtu"/>'
                                           '</Collection></VTKFile>')
            (run / 'result.vtu').write_text(
                '<VTKFile><UnstructuredGrid><Piece NumberOfCells="3"><CellData>'
                '<DataArray Name="CauchyStress" NumberOfComponents="6">'
                '0 0 0 200 0 0  0 0 0 200.01 0 0  0 0 0 200.02 0 0</DataArray>'
                '<DataArray Name="region_id">0 1 2</DataArray>'
                '</CellData></Piece></UnstructuredGrid></VTKFile>')
        control = self.call('analyze_voxel_shear_patch', run_id='a' * 32)
        oriented = self.call('analyze_voxel_shear_patch', run_id='b' * 32)
        self.assertTrue(control['passed'])
        self.assertAlmostEqual(control['components']['XY']['spread'], 0.02)
        self.assertIsNone(oriented['passed'])
        self.assertEqual([row['region_id'] for row in oriented['xy_by_region']], [0, 1, 2])

    def test_invalid_cut_planes_leave_current_revision_and_files_intact(self):
        state = project_state(self.project)
        inputs = set((self.project / 'inputs').iterdir())
        with patch('project.load_settings', return_value={'gmsh': 'gmsh'}):
            for cuts in ([3, 3], [7, 3], [3, 10]):
                with self.subTest(cuts=cuts), self.assertRaises(ValueError):
                    self.prepare(state['revision'], cuts)
                self.assertEqual(project_state(self.project), state)
                self.assertEqual(set((self.project / 'inputs').iterdir()), inputs)

    def test_lab_axis_rotation_is_converted_without_changing_mesh_or_boundary(self):
        state = project_state(self.project)
        result = self.call('set_material_rotations', revision=state['revision'], axis='z',
                           angles_deg={'grain_0001': 0, 'grain_0002': 15, 'grain_0003': 30})
        current = project_state(self.project)
        self.assertEqual(result['axis'], 'z')
        self.assertEqual(current['mesh'], state['mesh'])
        self.assertEqual(current['case']['boundary_conditions'], state['case']['boundary_conditions'])
        for name, angle in zip(current['case']['materials'], (0, 15, 30), strict=True):
            self.assertEqual(current['case']['materials'][name]['orientation']['angles'], [radians(angle), 0, 0])
        with self.assertRaises(ValueError):
            self.call('set_material_rotations', revision=current['revision'], axis='z',
                      angles_deg={'grain_0001': 20, 'missing': 5})
        self.assertEqual(project_state(self.project), current)

    def test_patch_layout_uses_approximate_thirds_or_the_exact_requested_cuts(self):
        with patch('project_mcp.call', side_effect=lambda action, **args: args):
            default = prepare_voxel_shear_patch(revision=0, side=1, divisions=10, region_count=3, layer_axis='x')
            self.assertEqual(default['after_layers'], [3, 7])
            exact = prepare_voxel_shear_patch(revision=0, side=1, divisions=6, region_count=3,
                                             after_layers=[1, 4], layer_axis='z')
            self.assertEqual(exact['after_layers'], [1, 4])
            self.assertEqual(exact['layer_axis'], 'z')

    def test_agent_cannot_replace_the_patch_with_cad_in_the_same_turn(self):
        TURNS[self.project] = ChatTurn()
        self.addCleanup(TURNS.pop, self.project, None)
        with patch('project.load_settings', return_value={'gmsh': 'gmsh'}):
            self.prepare(self.prepared['revision'], [3, 7])
        before = project_state(self.project)
        with self.assertRaisesRegex(ValueError, 'воксельный патч|voxel patch'):
            self.call('generate_cad_mesh', recipe={}, replace_active_cad=True)
        self.assertEqual(project_state(self.project), before)

    def test_patch_tool_protects_active_cad_without_explicit_replacement(self):
        replace_input(self.project, 'generate_cad_mesh',
                      {'mesh_size': 0.6, 'steps': [{'op': 'box', 'id': 'block',
                                                  'origin': [0, 0, 0], 'size': [1, 1, 1]}]})
        state = project_state(self.project)
        with self.assertRaisesRegex(ValueError, 'CAD'):
            self.prepare(state['revision'], [3, 7])
        self.assertEqual(project_state(self.project), state)


if __name__ == '__main__':
    unittest.main()
