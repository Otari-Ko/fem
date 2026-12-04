# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3"]
# ///

from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import uuid

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from project import START_REQUEST_FIELD, create_project, read_json, start_run, write_json


class RunRequestTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.project = create_project(scratch.name, 'launch')
        self.case = {'mesh': {'path': 'mesh.msh'}}
        self.launches = []
        self.drop_response = False

        async def solver(project, tool, args):
            self.assertEqual(tool, 'fem_start')
            run_id = uuid.uuid4().hex
            directory = project / 'runs' / run_id
            directory.mkdir()
            write_json(directory / 'case.json', read_json(Path(args['case_path'])))
            (directory / 'run.log').touch()
            write_json(directory / 'status.json', {'state': 'succeeded', 'pvd_path': 'result.pvd'})
            self.launches.append(run_id)
            if self.drop_response:
                raise TimeoutError('solver response lost')
            return {'run_id': run_id, 'state': 'running'}

        for stub in (
            patch('project.validated_run_state', return_value={'case': self.case, 'revision': 1, 'solver': 'fem'}),
            patch('project.fem_solver_path', return_value=Path(sys.executable)),
            patch('project.solver_tool', side_effect=solver),
        ):
            stub.start()
            self.addCleanup(stub.stop)

    def test_completed_retry_after_lost_adapter_response_recovers_from_case_snapshot(self):
        request = uuid.uuid4().hex
        self.drop_response = True
        with self.assertRaises(TimeoutError):
            start_run(self.project, request)
        recovered = start_run(self.project, request)
        self.assertEqual(recovered['state'], 'succeeded')
        self.assertEqual(self.launches, [recovered['run_id']])
        self.assertNotIn(START_REQUEST_FIELD, self.case)

    def test_same_operation_replays_but_a_new_operation_can_run_same_case(self):
        first_request = uuid.uuid4().hex
        first = start_run(self.project, first_request)
        self.assertEqual(start_run(self.project, first_request)['run_id'], first['run_id'])
        second = start_run(self.project, uuid.uuid4().hex)
        self.assertNotEqual(first['run_id'], second['run_id'])
        self.assertEqual(len(self.launches), 2)

    def test_chat_can_start_again_after_editing_the_case(self):
        turn = uuid.uuid4().hex
        first = start_run(self.project, chat_turn=turn)
        self.assertEqual(start_run(self.project, chat_turn=turn)['run_id'], first['run_id'])
        saved = self.project / 'project.json'
        write_json(saved, {**read_json(saved), 'revision': 1})
        second = start_run(self.project, chat_turn=turn)
        self.assertNotEqual(first['run_id'], second['run_id'])
        self.assertEqual(len(self.launches), 2)


if __name__ == '__main__':
    unittest.main()
