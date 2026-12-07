# /// script
# requires-python = ">=3.11"
# dependencies = ["gmsh==4.15.2", "numpy==2.4.3"]
# ///

import math
from pathlib import Path
import sys
import tempfile
import unittest

import gmsh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from mesh import gmsh_model
from mesh_mass import mass_report


class MeshMassTest(unittest.TestCase):
    def test_axisymmetric_quad_uses_fem_quadrature_for_hrz_mass(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'annular_section.msh'
            with gmsh_model():
                face = gmsh.model.occ.addRectangle(1, 0, 0, 2, 2)
                gmsh.model.occ.synchronize()
                for _, edge in gmsh.model.getEntities(1):
                    gmsh.model.mesh.setTransfiniteCurve(edge, 2)
                gmsh.model.mesh.setTransfiniteSurface(face)
                gmsh.model.mesh.setRecombine(2, face)
                gmsh.model.mesh.generate(2)
                gmsh.write(str(path))
            for rule, minimum, maximum in [('full', 3, 5), ('reduced', 4, 4)]:
                with self.subTest(rule=rule):
                    report = mass_report(path, 'axisymmetric', rule, 1, None)
                    self.assertAlmostEqual(report['total'], 16 * math.pi)
                    self.assertAlmostEqual(report['minimum'], minimum * math.pi)
                    self.assertAlmostEqual(report['maximum'], maximum * math.pi)


if __name__ == '__main__':
    unittest.main()
