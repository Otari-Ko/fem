"""Regression cases for imported linear simplices and their physical groups."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from boundary_validation import boundary_records, check_boundary_conditions
from mesh import import_mesh, section_mesh
from mesh_boundary import boundary_markers
from mesh_mass import mass_report
from project import create_project, default_case, project_state, replace_input, save_case, validate_case


def write_tet_cube(path: Path, height: float = 1):
    points = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    points = [(x, y, z * height) for x, y, z in points]
    ring = [2, 3, 4, 8, 5, 6]
    cells = [(1, a, b, 7) for a, b in zip(ring, ring[1:] + ring[:1])]
    faces = Counter(tuple(sorted(face)) for cell in cells for face in combinations(cell, 3))
    surfaces = ['left', 'right', 'bottom', 'top', 'back', 'front', 'inner interface']
    elements = []
    for face, count in faces.items():
        if count == 1:
            axis = next(k for k in range(3) if len({points[n - 1][k] for n in face}) == 1)
            tag = 1 + 2 * axis + int(points[face[0] - 1][axis] > 0)
        elif face == (1, 3, 7):
            tag = 7
        else:
            continue
        elements.append((2, 2, tag, tag, *face))
    elements.extend((4, 2, 1 + i % 2, 1 + i % 2, *cell) for i, cell in enumerate(cells))
    def records(rows):
        return [' '.join(map(str, (i, *row))) for i, row in enumerate(rows, 1)]

    path.write_text('\n'.join(['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$PhysicalNames', '9',
        *[f'2 {i} "{name}"' for i, name in enumerate(surfaces, 1)], '3 1 "matrix"', '3 2 "insert"',
        '$EndPhysicalNames', '$Nodes', '8', *records(points), '$EndNodes', '$Elements', str(len(elements)),
        *records(elements), '$EndElements', '']))


class SimplexWorkbenchTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        source = Path(directory.name) / 'source.msh'
        self.mesh = source.with_name('cube.msh')
        write_tet_cube(source)
        self.info = import_mesh(source, self.mesh)
        self.case = default_case(str(self.mesh), self.info)

    def test_import_materials_section_and_masses(self):
        self.assertEqual(self.info['types'], {'Tetrahedron 4': 6})
        self.assertEqual(set(self.case['materials']), {'matrix', 'insert'})
        self.assertEqual(self.case['mesh']['default_integration']['rule'], 'reduced')
        self.assertIn('region_id', self.case['output']['fields'])
        section = section_mesh(self.mesh)
        self.assertEqual(section['tetrahedra'], 6)
        self.assertEqual(set(section['groups']), {'matrix', 'insert'})
        report = mass_report(self.mesh, 'three_dimensional', 'reduced', 2, 1)
        self.assertAlmostEqual(report['total'], 2)
        self.assertAlmostEqual(report['node_mass'], 0.5)
        self.assertEqual(mass_report(self.mesh, 'three_dimensional', 'reduced', None, 1, 0.25),
                         {'total': 2, 'minimum': 0.25, 'maximum': 0.25, 'node_mass': 0.25})

    def test_cosine_cycle_and_shared_face_constraint(self):
        law = {'type': 'one_minus_cos', 'T': 0.004}
        time = {'dt': 0.0001, 't_end': law['T']}
        conditions = [{'kind': 'dirichlet', 'group': 'left', 'fix': ['x'],
                       'value': 1, 'amplitude': 'smooth'}]
        bc = {'boundary': conditions, 'amplitudes': {'smooth': law}}

        def check():
            check_boundary_conditions(self.mesh, bc, self.info['groups'], time, 3)

        check()
        # The endpoint values agree with a clamp, but the peak at T/2 conflicts.
        conditions.append({'kind': 'dirichlet', 'group': 'top', 'fix': ['x'], 'value': 0})
        with self.assertRaises(ValueError):
            check()
        conditions.pop()
        for bad in (0, -1, True, '0.004', float('inf')):
            law['T'] = bad
            with self.subTest(T=bad), self.assertRaisesRegex(ValueError, 'T > 0'):
                check()

    def test_stability_can_be_saved_before_preflight(self):
        project = create_project(str(self.mesh.parent), 'stability')
        replace_input(project, 'import_mesh', {'path': str(self.mesh)})
        state = project_state(project)
        case = state['case']
        case['stability'] = {'enabled': True, 'hourglass_limit': 0.1}
        with patch('project._solver_diagnostic', side_effect=ValueError('STABILITY STOP step=0 COURANT')) as solver:
            save_case(project, case, state['revision'])
            solver.assert_not_called()
            self.assertEqual(validate_case(project, preflight=True)['issues'], ['STABILITY STOP step=0 COURANT'])
        with patch('project._solver_diagnostic', return_value=['[fem_run] STABILITY WARNING QUASISTATIC passages=12']):
            report = validate_case(project, preflight=True)
            self.assertTrue(report['valid'])
            self.assertEqual(len(report['warnings']), 1)
        state = project_state(project)
        case['mesh'].update(mass_from_dt=True, node_mass=1)
        with self.assertRaises(ValueError):
            save_case(project, case, state['revision'])
        self.assertEqual(project_state(project)['revision'], state['revision'])

    def test_triangle_normals_and_internal_pressure(self):
        markers = boundary_markers(self.mesh, self.mesh.stat().st_mtime_ns)
        for group, axis, sign in [('left', 0, -1), ('right', 0, 1), ('top', 1, 1), ('front', 2, 1)]:
            self.assertEqual(len(markers[group]), 1)
            np.testing.assert_allclose(markers[group][0]['outward'], sign * np.eye(3)[axis])
        self.assertIsNone(markers['inner interface'][0]['outward'])
        bc = self.case['boundary_conditions']
        bc['boundary'] = [{'kind': 'pressure', 'group': 'right', 'value': 1}]
        check_boundary_conditions(self.mesh, bc, self.info['groups'], self.case['time'], 3)
        bc['boundary'][0]['group'] = 'inner interface'
        with self.assertRaises(ValueError):
            check_boundary_conditions(self.mesh, bc, self.info['groups'], self.case['time'], 3)

    def test_thin_tets_reduce_the_initial_time_step(self):
        source = self.mesh.with_name('thin22.msh')
        write_tet_cube(source, height=0.001)
        dest = source.with_name('thin41.msh')
        info = import_mesh(source, dest)
        case = default_case(str(dest), info)
        self.assertGreater(info['minimum_cell_inradius'], 0)
        self.assertLess(info['minimum_cell_inradius'], 0.0005)
        dt = case['time']['dt']
        self.assertGreater(dt, 0)
        self.assertLess(dt, self.case['time']['dt'])

    def test_periodic_rows_without_a_surface_group(self):
        bc = self.case['boundary_conditions']
        periodic = {'kind': 'periodic', 'H': [[0, .01, 0], [0, 0, 0], [0, 0, 0]], 'amplitude': 'ramp'}
        bc['boundary'] = [periodic]
        self.assertEqual(boundary_records([periodic]), [([0], {'id': 1, 'groups': [], 'condition': periodic})])
        check_boundary_conditions(self.mesh, bc, self.info['groups'], self.case['time'], 3)
        for malformed in [dict(periodic, H=[[0, 1], [0, 0]]), dict(periodic, amplitude=''), dict(periodic, group='right')]:
            with self.subTest(malformed=malformed), self.assertRaises(ValueError):
                check_boundary_conditions(self.mesh, {**bc, 'boundary': [malformed]}, self.info['groups'], self.case['time'], 3)

    def test_existing_tet_case_can_repair_quadrature_and_switch_damping(self):
        project = create_project(str(self.mesh.parent), 'settings')
        replace_input(project, 'import_mesh', {'path': str(self.mesh)})
        state = project_state(project)
        case = state['case']
        case['mesh']['default_integration']['rule'] = 'full'
        with self.assertRaisesRegex(ValueError, 'Tet4'):
            save_case(project, case, state['revision'])
        case['mesh']['default_integration']['rule'] = 'reduced'
        case['time']['mass_damping'] = 2
        with self.assertRaises(ValueError):
            save_case(project, case, state['revision'])
        del case['time']['damping']
        del case['mesh']['density']
        case['mesh']['node_mass'] = 0.1
        save_case(project, case, state['revision'])
        self.assertEqual(project_state(project)['case'], case)

    def test_mixed_quad_triangle_mass_and_shared_edge(self):
        source = self.mesh.with_name('mixed22.msh')
        source.write_text('\n'.join(['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$PhysicalNames', '3',
            '1 1 "right"', '1 2 "interface"', '2 1 "body"', '$EndPhysicalNames', '$Nodes', '6',
            '1 1 0 0', '2 2 0 0', '3 2 1 0', '4 1 1 0', '5 3 0 0', '6 3 1 0', '$EndNodes', '$Elements', '5',
            '1 1 2 1 1 5 6', '2 1 2 2 2 2 3', '3 3 2 1 1 1 2 3 4', '4 2 2 1 1 2 5 6', '5 2 2 1 1 2 6 3',
            '$EndElements', '']))
        mesh = source.with_name('mixed41.msh')
        info = import_mesh(source, mesh)
        case = default_case(str(mesh), info)
        self.assertEqual(case['mesh']['default_integration']['rule'], 'reduced')
        self.assertAlmostEqual(mass_report(mesh, 'plane_strain', 'reduced', 1, None)['total'], 2)
        self.assertAlmostEqual(mass_report(mesh, 'axisymmetric', 'reduced', 1, None)['total'], 8 * np.pi)
        markers = boundary_markers(mesh, mesh.stat().st_mtime_ns)
        np.testing.assert_allclose(markers['right'][0]['outward'], [1, 0, 0])
        self.assertIsNone(markers['interface'][0]['outward'])
        bc = {'boundary': [{'kind': 'pressure', 'group': 'interface', 'value': 1}]}
        with self.assertRaises(ValueError):
            check_boundary_conditions(mesh, bc, info['groups'], case['time'], 2)


if __name__ == '__main__':
    unittest.main()
