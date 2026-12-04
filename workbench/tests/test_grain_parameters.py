# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3"]
# ///

from copy import deepcopy
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from project import (create_project, grain_orientations, project_state, replace_input,
                     save_case, set_grain_parameters, set_material_orientation, validate_case, write_json)


class GrainParametersTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.project = create_project(scratch.name, 'grains')
        replace_input(self.project, 'generate_mesh', {
            'shape': 'polycrystal', 'length': 2, 'width': 2, 'height': 2,
            'grains': 3, 'seed': 17,
        })
        self.state = project_state(self.project)
        self.case = self.state['case']
        self.groups = ['grain_0001', 'grain_0002', 'grain_0003']
        self.angles = grain_orientations(self.project, self.case, self.groups)
        self.assertEqual(set(self.angles), set(self.groups))
        self.assertTrue(validate_case(self.project)['valid'])

    def test_scoped_edit_preserves_every_orientation(self):
        group = self.groups[1]
        result = set_grain_parameters(self.project, self.state['revision'], group, elastic_scale=0.88)
        current = project_state(self.project)['case']
        self.assertEqual(current['mesh'], self.case['mesh'])
        self.assertEqual(current['materials']['body']['params'], self.case['materials']['body']['params'])
        self.assertEqual(current['materials'][result['material']]['groups'], [group])
        self.assertEqual({key: value['after'] for key, value in result['changed'].items()},
                         {'c11': 94424, 'c12': 53592, 'c44': 42504})
        self.assertEqual(grain_orientations(self.project, current, self.groups), self.angles)
        self.assertTrue(validate_case(self.project)['valid'])

    def test_legacy_shared_table_can_be_repaired_exactly(self):
        edited = deepcopy(self.case)
        source = edited['materials']['body']
        source['groups'] = self.groups[:2]
        edited['materials']['second'] = {**source, 'groups': self.groups[2:]}
        write_json(self.project / 'project.json', {**self.state, 'case': edited})
        self.assertFalse(validate_case(self.project)['valid'])
        save_case(self.project, edited, self.state['revision'], split_orientation_tables=True)
        current = project_state(self.project)
        self.assertEqual(current['revision'], self.state['revision'] + 1)
        self.assertEqual(grain_orientations(self.project, current['case'], self.groups), self.angles)
        self.assertTrue(validate_case(self.project)['valid'])

    def test_material_angles_must_be_inside_orientation(self):
        invalid = deepcopy(self.case)
        angles = [0, 0.17453292519943295, 0]
        invalid['materials']['body']['angles'] = angles
        with self.assertRaisesRegex(ValueError, r'orientation\.angles'):
            save_case(self.project, invalid, self.state['revision'])
        self.assertEqual(project_state(self.project), self.state)

        write_json(self.project / 'project.json', {**self.state, 'case': invalid})
        orientation = {'type': 'euler_bunge', 'angles': angles}
        result = set_material_orientation(self.project, self.state['revision'], 'body', orientation)
        self.assertEqual(result['orientation'], orientation)
        expected = deepcopy(self.case)
        expected['materials']['body']['orientation'] = orientation
        self.assertEqual(project_state(self.project)['case'], expected)

        cylindrical = {'type': 'cylindrical', 'axis': 'X', 'origin': [0, 1.5, 0]}
        set_material_orientation(self.project, result['revision'], 'body', cylindrical)
        expected['materials']['body']['orientation'] = cylindrical
        self.assertEqual(project_state(self.project)['case'], expected)
        self.assertTrue(validate_case(self.project)['valid'])


if __name__ == '__main__':
    unittest.main()
