# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3"]
# ///

from copy import deepcopy
from math import sqrt
from pathlib import Path
import sys
import tempfile
import unittest
import gmsh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from mesh import gmsh_model
from project import (cad_meshing, create_project, edit_active_mesh, mesh_data, mesh_dimensions, project_state, refine_cad_mesh,
                     rename_surface_groups, replace_input, restore_cad_surface_names, save_case, validate_case)


class MeshControlsTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.project = create_project(scratch.name, 'mesh-controls')
        self.recipe = {'steps': [{'op': 'box', 'id': 'body', 'origin': [0, 0, 0], 'size': [3, 2, 1]}],
                       'mesh_size': 1, 'refinements': [{'groups': ['xmin'], 'size': 0.8, 'distance': 0.3}]}
        replace_input(self.project, 'generate_cad_mesh', self.recipe)

    def add_references(self):
        state = project_state(self.project)
        case = state['case']
        case['boundary_conditions']['boundary'] = [{'kind': 'dirichlet', 'group': 'xmin', 'fix': ['x'], 'value': 0}]
        case['probes'] = {'csv': 'probes.csv', 'every_n_steps': 1, 'fields': [
            {'name': 'u_x', 'type': 'displacement', 'node_set': 'xmax', 'component': 0},
        ]}
        save_case(self.project, case, state['revision'])
        return project_state(self.project)

    def test_dimensions_follow_active_mesh_and_count_shared_edges_once(self):
        cad = mesh_dimensions(self.project)
        self.assertEqual(cad['target_element_size'], 1)
        self.assertEqual([round(cad['bounds'][axis]['extent'], 8) for axis in 'xyz'], [3, 2, 1])

        source = self.project / 'triangles.msh'
        with gmsh_model():
            face = gmsh.model.addDiscreteEntity(2)
            gmsh.model.mesh.addNodes(2, face, [10, 20, 30, 40], [-2, 5, 0, 0, 5, 0, 0, 8, 0, -2, 8, 0])
            gmsh.model.mesh.addElementsByType(face, 2, [1, 2], [10, 20, 30, 10, 30, 40])
            gmsh.write(str(source))
        replace_input(self.project, 'import_mesh', {'path': str(source)})
        active = project_state(self.project)
        report = mesh_dimensions(self.project)
        self.assertNotEqual(report['mesh_path'], cad['mesh_path'])
        self.assertEqual(report['bounds']['x'], {'min': -2, 'max': 0, 'extent': 2})
        self.assertEqual(report['bounds']['y'], {'min': 5, 'max': 8, 'extent': 3})
        self.assertEqual(report['bounds']['z']['extent'], 0)
        self.assertIsNone(report['length_unit'])
        self.assertIsNone(report['target_element_size'])
        edges = report['element_edge_lengths']
        self.assertEqual((edges['count'], edges['min'], edges['median']), (5, 2, 3))
        self.assertAlmostEqual(edges['max'], sqrt(13))
        self.assertEqual(project_state(self.project), active)

    def test_batch_rename_and_global_size_preserve_references_and_rules(self):
        before = self.add_references()
        with self.assertRaises(ValueError):
            rename_surface_groups(self.project, {'xmin': 'ymax', 'xmax': 'end'}, before['revision'])
        self.assertEqual(project_state(self.project), before)
        result = rename_surface_groups(self.project, {'xmin': 'xmax', 'xmax': 'load'}, before['revision'])
        renamed = project_state(self.project)
        rules = cad_meshing(self.project, renamed)['refinements']
        self.assertEqual(rules[0]['groups'], ['xmax'])
        self.assertEqual(renamed['case']['boundary_conditions']['boundary'][0]['group'], 'xmax')
        self.assertEqual(renamed['case']['probes']['fields'][0]['node_set'], 'load')

        resized = refine_cad_mesh(self.project, None, result['revision'], mesh_size=0.7)
        current = project_state(self.project)
        self.assertEqual(resized['mesh_size'], 0.7)
        self.assertEqual(resized['inactive_refinements'], rules)
        self.assertEqual(mesh_data(self.project, current)['groups'], mesh_data(self.project, renamed)['groups'])
        expected = deepcopy(renamed['case'])
        expected['mesh']['path'] = current['mesh']
        self.assertEqual(current['case'], expected)
        self.assertTrue(validate_case(self.project)['valid'])

    def test_restore_names_uses_the_same_cad_faces(self):
        initial = project_state(self.project)
        rename_surface_groups(self.project, {'xmin': 'support', 'xmax': 'load'}, initial['revision'])
        named = project_state(self.project)
        replace_input(self.project, 'generate_cad_mesh', {**self.recipe, 'mesh_size': 0.9})
        before = self.add_references()
        plan = restore_cad_surface_names(self.project, before['revision'])
        self.assertEqual(plan['previous_mesh'], named['mesh'])
        self.assertEqual(plan['renamed'], {'xmin': 'support', 'xmax': 'load'})
        self.assertEqual(project_state(self.project), before)
        restored = restore_cad_surface_names(self.project, before['revision'], plan['previous_mesh'], preview=False)
        after = project_state(self.project)
        self.assertTrue(restored['applied'])
        self.assertEqual(after['case']['boundary_conditions']['boundary'][0]['group'], 'support')
        self.assertEqual(after['case']['probes']['fields'][0]['node_set'], 'load')
        self.assertEqual(mesh_data(self.project, after)['elements'], mesh_data(self.project, before)['elements'])
        self.assertTrue(validate_case(self.project)['valid'])

    def test_subdivision_of_imported_hex8_keeps_the_case(self):
        mesh = self.project / project_state(self.project)['mesh']
        replace_input(self.project, 'import_mesh', {'path': str(mesh)})
        before = self.add_references()
        initial = mesh_data(self.project, before)
        refined = edit_active_mesh(self.project, before['revision'], 'subdivide', {})
        current = project_state(self.project)
        self.assertEqual(refined['elements'], 8 * initial['elements'])
        self.assertEqual(mesh_data(self.project, current)['groups'], initial['groups'])
        self.assertEqual(mesh_data(self.project, current)['bounds'], initial['bounds'])
        expected = deepcopy(before['case'])
        expected['mesh']['path'] = current['mesh']
        self.assertEqual(current['case'], expected)
        self.assertTrue(validate_case(self.project)['valid'])


if __name__ == '__main__':
    unittest.main()
