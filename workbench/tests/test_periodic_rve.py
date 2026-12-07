"""Periodic seam geometry, grain identity and per-grain texture regressions."""
from itertools import product
from pathlib import Path
import math
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from mesh import gmsh_model, gmsh, import_mesh
from periodic_rve import audit
from project import (create_project, inspect_grain_texture, periodic_mesh, project_state, replace_input,
                     preview_grain, select_preview_grain, set_grain_texture, set_material_orientation, undo_case)


def hex_grid(source, *, discontinuity=False):
    points = list(product(range(3), repeat=3))
    tags = {p: i for i, p in enumerate(points, 1)}
    offsets = [(0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1)]
    cells = []
    for i, (x, y, z) in enumerate(product(range(2), repeat=3), 1):
        region = 2 if discontinuity and x else 1
        nodes = [tags[x+a, y+b, z+c] for a, b, c in offsets]
        cells.append(' '.join(map(str, (i, 5, 2, region, region, *nodes))))
    lines = []
    for pos in points:
        coord = list(pos)
        if pos == (2,1,1):
            coord[1] += .0001  # Face class of two.
        if pos == (2,2,1):
            coord[2] += .0002  # Edge class of four.
        lines.append(' '.join(map(str, (tags[pos], *coord))))
    source.write_text('\n'.join(['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$PhysicalNames', '2',
        '3 1 "leftgrain"', '3 2 "rightgrain"', '$EndPhysicalNames', '$Nodes', str(len(points)), *lines,
        '$EndNodes', '$Elements', str(len(cells)), *cells, '$EndElements', '']))


def coordinates(path):
    with gmsh_model(path):
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        return dict(zip(tags.tolist(), xyz.reshape(-1, 3).tolist()))


class PeriodicRveTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.project = create_project(self.root, 'RVE')

    def test_hex_face_edge_classes_and_undo(self):
        source = self.root / 'grid.msh'
        hex_grid(source)
        replace_input(self.project, 'import_mesh', {'path': str(source)})
        old = project_state(self.project)
        old_file = self.project / old['mesh']
        original = old_file.read_bytes()
        with self.assertRaises(ValueError):
            periodic_mesh(self.project, 1e-8, align=True, revision=old['revision'])
        self.assertEqual(project_state(self.project), old)
        report = periodic_mesh(self.project, .0003, align=True, revision=old['revision'])
        self.assertGreater(report['minimum_jacobian'], 0)
        self.assertEqual([a['facets'] for a in report['axes']], [4, 4, 4])
        self.assertEqual((report['aligned_nodes'], report['moved_nodes'], report['max_gap']), (6, 0, 0))
        current = project_state(self.project)
        new_file = self.project / current['mesh']
        self.assertEqual(old_file.read_bytes(), original)
        self.assertEqual(original.split(b'$EndNodes')[1], new_file.read_bytes().split(b'$EndNodes')[1])
        self.assertEqual(original.split(b'$Nodes')[0], new_file.read_bytes().split(b'$Nodes')[0])
        before, after = coordinates(old_file), coordinates(new_file)
        self.assertEqual(before.keys(), after.keys())
        self.assertEqual(sum(before[i] != after[i] for i in before), 6)
        self.assertIn([1.,1.,1.], after.values())
        self.assertEqual(periodic_mesh(self.project, 1e-10, align=True, revision=current['revision'])['revision'], current['revision'])
        self.assertEqual(undo_case(self.project, current['revision'])['mesh'], old['mesh'])

    def test_different_seam_grain_rejected(self):
        source = self.root / 'grid.msh'
        hex_grid(source, discontinuity=True)
        mesh = source.with_name('import.msh')
        import_mesh(source, mesh)
        with self.assertRaisesRegex(ValueError, 'leftgrain.*rightgrain'):
            audit(mesh, .0003)

    def test_different_tet_face_diagonal_rejected(self):
        # Fill the cell by connecting each oriented exterior triangle to the same interior point.
        points = list(product((0., 1.), repeat=3)) + [(.5, .5, .5)]
        corners = np.array(points[:8])
        for flipped in (False, True):
            cells = []
            for axis, side in product(range(3), (0, 1)):
                ring = sorted(np.flatnonzero(corners[:, axis] == side), key=lambda k: math.atan2(
                    corners[k, (axis+2)%3]-.5, corners[k, (axis+1)%3]-.5))
                if flipped and (axis, side) == (0, 1):
                    ring = ring[1:] + ring[:1]
                for a, b, c in ((ring[0],ring[1],ring[2]), (ring[2],ring[3],ring[0])):
                    if np.linalg.det(corners[[a,b,c]]-.5) < 0: b, c = c, b
                    cells.append(f'{len(cells)+1} 4 2 1 1 9 {a+1} {b+1} {c+1}')
            source = self.root / 'cube.msh'
            source.write_text('\n'.join(['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$PhysicalNames', '1',
                '3 1 "crystal"', '$EndPhysicalNames', '$Nodes', '9',
                *(' '.join(map(str, (i, *xyz))) for i, xyz in enumerate(points,1)), '$EndNodes', '$Elements',
                str(len(cells)), *cells, '$EndElements', '']))
            if flipped:
                with self.assertRaisesRegex(ValueError, 'X'):
                    audit(source)
            else:
                self.assertEqual(audit(source)[0]['moved_nodes'], 0)

    def test_preview_selection_is_scoped_to_the_mesh(self):
        source = self.root / 'grid.msh'
        hex_grid(source)
        replace_input(self.project, 'import_mesh', {'path': str(source)})
        old = project_state(self.project)
        select_preview_grain(self.project, old['revision'], 'leftgrain')
        self.assertEqual(preview_grain(self.project, old), 'leftgrain')
        with self.assertRaises(ValueError):
            select_preview_grain(self.project, old['revision'], 'missing')
        self.assertEqual(old, project_state(self.project))
        periodic_mesh(self.project, .0003, align=True, revision=old['revision'])
        current = project_state(self.project)
        self.assertIsNone(preview_grain(self.project, current))
        with self.assertRaises(ValueError):
            select_preview_grain(self.project, old['revision'], 'leftgrain')
        select_preview_grain(self.project, current['revision'], None)
        self.assertIsNone(preview_grain(self.project, current))

    def test_seam_reports_nonuniform_crystal_field(self):
        source = self.root / 'grid.msh'
        hex_grid(source)
        replace_input(self.project, 'import_mesh', {'path': str(source)})
        old = project_state(self.project)
        material, = old['case']['materials']
        set_material_orientation(self.project, old['revision'], material, {'type':'cylindrical', 'axis':'Z'})
        report = periodic_mesh(self.project, .0003)
        self.assertEqual(report['nonuniform_grains'], ['leftgrain'])
        set_grain_texture(self.project, report['revision'], seed=17)
        self.assertEqual(periodic_mesh(self.project, .0003)['nonuniform_grains'], [])

    def test_seed_and_degrees_shared_material(self):
        replace_input(self.project, 'generate_mesh', {'shape':'polycrystal', 'length':2, 'width':2,
                      'height':2, 'grains':3, 'seed':17})
        old = project_state(self.project)
        seed = set_grain_texture(self.project, old['revision'], seed=41)
        original = seed['degrees']
        self.assertEqual(len(set(map(tuple, original.values()))), 3)
        self.assertEqual(inspect_grain_texture(self.project)['degrees'], original)
        with self.assertRaises(ValueError):
            set_grain_texture(self.project, old['revision'], seed=19)
        with self.assertRaises(ValueError):
            set_grain_texture(self.project, seed['revision'], degrees={'grain_0001':[0,0,math.nan]})
        manual = {**original, 'grain_0001':[10,20,30]}
        saved = set_grain_texture(self.project, seed['revision'], degrees=manual)
        for group, row in inspect_grain_texture(self.project)['degrees'].items():
            np.testing.assert_allclose(row, manual[group])
        current = project_state(self.project)
        self.assertEqual(current['mesh'], old['mesh'])
        self.assertEqual(current['case']['materials']['body']['params'], old['case']['materials']['body']['params'])
        self.assertEqual(set_grain_texture(self.project, saved['revision'], seed=41)['degrees'], original)
