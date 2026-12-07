# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3"]
# ///

import json
import os
from pathlib import Path
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from paraview_options import ExportOptions, ViewOptions
from paraview_session import command_view, export_status, open_preview
from project import list_runs, preview_result
from results import run_console


class RunConsoleTest(unittest.TestCase):
    def test_full_gif_job_is_reusable_and_keeps_its_final_reply(self):
        with tempfile.TemporaryDirectory() as work:
            run = Path(work).resolve() / ('a' * 32)
            session_id = 'b' * 32
            session = run / f'.paraview-{session_id}'
            session.mkdir(parents=True)
            (run / '.paraview-session.json').write_text(json.dumps({'session_id': session_id, 'pid': os.getpid()}))
            (session / 'ready.json').write_text(json.dumps({'result': {'frames': 100, 'export_jobs': True}}))
            options = ExportOptions(format='gif').model_dump(exclude_none=True)
            self.assertEqual(options['stride'], 1)
            self.assertEqual(ViewOptions(field='CauchyStress', component='XY').component, 'XY')

            job = command_view(run, 'export', options)
            self.assertEqual((job['state'], job['total_frames']), ('queued', 100))
            job_id = job['job_id']
            self.assertEqual(command_view(run, 'export', options)['job_id'], job_id)
            self.assertEqual(len(list(session.glob('request-*.json'))), 1)

            (session / f'progress-{job_id}.json').write_text(json.dumps({
                'state': 'running', 'frames_done': 52, 'total_frames': 100,
            }))
            self.assertEqual(export_status(run, job_id, 0)['frames_done'], 52)
            artifact = run / 'visualization' / 'animation.gif'
            artifact.touch()
            (session / f'reply-{job_id}.json').write_text(json.dumps({
                'result': {'path': str(artifact), 'frames': list(range(100)), 'fps': 12},
            }))
            (run / '.paraview-session.json').unlink()
            result = export_status(run, job_id, 0)
            self.assertEqual((result['state'], result['frames_done'], result['path']), ('succeeded', 100, str(artifact)))
            self.assertEqual(result['frames'], list(range(100)))

    def test_preview_starts_using_the_result_view_script(self):
        with tempfile.TemporaryDirectory() as work:
            run = Path(work).resolve()
            saved = run / 'result_000300.vtu'
            log = run / 'paraview.log'
            with patch('paraview_session.make_state') as state, \
                    patch('paraview_session._launch', return_value=(SimpleNamespace(pid=123), log)) as launch:
                report = open_preview(run, [(0.3, saved)], 'paraview')
            pvd = Path(report['pvd_path'])
            scene = pvd.parent / 'scene.pvsm'
            self.assertEqual(json.loads((pvd.parent / 'startup.json').read_text()), {
                'pvd': str(pvd), 'preset': 'result', 'frame': -1, 'view': {}, 'state': str(scene),
            })
            state.assert_called_once_with(pvd, scene)
            directory, executable, args, environment = launch.call_args.args
            self.assertEqual((directory, executable), (run, 'paraview'))
            self.assertEqual(args[:-1], ['--disable-registry', '--script'])
            self.assertEqual(Path(args[-1]).name, 'paraview_driver.py')
            self.assertEqual(environment['FEM_WORKBENCH_VIEW_SESSION'], str(pvd.parent))

    def test_running_preview_only_opens_complete_frames_at_simulation_times(self):
        with tempfile.TemporaryDirectory() as work:
            project = Path(work).resolve()
            run_id = 'a' * 32
            directory = project / 'runs' / run_id
            directory.mkdir(parents=True)
            (directory / 'run.log').touch()
            (directory / 'case.json').write_text(json.dumps({'output': {'stem': 'result'},
                                                             'time': {'dt': 0.001}}))
            status = {'run_id': run_id, 'state': 'running'}
            with patch('project.run_status', return_value=status), patch('project.command_path', return_value='paraview'), \
                    patch('project.open_preview', return_value={}) as launch:
                self.assertNotIn('preview_step', list_runs(project)[0])
                with self.assertRaises(ValueError):
                    preview_result(project, run_id)
                launch.assert_not_called()
                complete = ('<VTKFile><UnstructuredGrid><Piece NumberOfPoints="1"><Points>'
                            '<DataArray format="ascii">0 0 0</DataArray></Points>'
                            '</Piece></UnstructuredGrid></VTKFile>\n')
                baseline = directory / 'result_000000.vtu'
                baseline.write_text(complete)
                self.assertEqual(list_runs(project)[0]['preview_step'], 0)
                saved = directory / 'result_000300.vtu'
                saved.write_text(complete)
                (directory / 'result_000600.vtu').write_text('<VTKFile>\n')
                outside = project / 'outside.vtu'
                outside.write_text(complete)
                (directory / 'result_000900.vtu').symlink_to(outside)
                (directory / 'other_000900.vtu').write_text(complete)
                self.assertEqual(list_runs(project)[0]['preview_step'], 300)
                preview_result(project, run_id)
                launch.assert_called_once_with(directory, [(0, baseline), (0.3, saved)], 'paraview')

                damaged = directory / 'result_000600.vtu'
                damaged.write_text(complete.replace('0 0 0', 'nan 0 inf'))
                launch.reset_mock()
                preview = preview_result(project, run_id)
                self.assertEqual(preview, {'displayed_step': 300, 'first_bad_step': 600})
                launch.assert_called_once_with(directory, [(0, baseline), (0.3, saved)], 'paraview')

                baseline.write_text(damaged.read_text())
                saved.write_text(damaged.read_text())
                launch.reset_mock()
                with self.assertRaises(ValueError):
                    preview_result(project, run_id)
                launch.assert_not_called()

    def test_opening_an_old_run_does_not_make_it_latest(self):
        with tempfile.TemporaryDirectory() as work:
            project = Path(work).resolve()
            old, new = 'a' * 32, 'b' * 32
            for run_id, timestamp in ((old, 1000), (new, 2000)):
                directory = project / 'runs' / run_id
                directory.mkdir(parents=True)
                case = directory / 'case.json'
                case.touch()
                os.utime(case, (timestamp, timestamp))
                (directory / 'run.log').touch()
                (directory / 'status.json').write_text('{"state":"succeeded"}')
            old_directory = project / 'runs' / old
            (old_directory / 'scene.pvsm').touch()
            os.utime(old_directory, (3000, 3000))
            self.assertEqual([run['run_id'] for run in list_runs(project)], [new, old])

    def test_running_console_only_counts_complete_frames(self):
        with tempfile.TemporaryDirectory() as work:
            project = Path(work).resolve()
            run_id = 'a' * 32
            directory = project / 'runs' / run_id
            directory.mkdir(parents=True)
            (directory / 'run.log').write_text('[fem_run] solver: steps=10\n[fem_run] running...\n')
            marker = directory / '.running'
            marker.touch()
            started = time.time() - 3
            os.utime(marker, (started, started))
            (directory / 'case.json').write_text(json.dumps({'output': {'stem': 'result'},
                                                             'time': {'dt': 0.1, 't_end': 1.0}}))
            (directory / 'result_000000.vtu').write_text('<VTKFile>\n</VTKFile>\n')
            next_frame = directory / 'result_000005.vtu'
            next_frame.write_text('<VTKFile>\n')
            (directory / 'other_000010.vtu').write_text('<VTKFile>\n</VTKFile>\n')
            first = run_console(project, run_id)
            self.assertIn('[fem_run] running...', first['text'])
            self.assertGreaterEqual(first['elapsed_seconds'], 3)
            self.assertEqual(first['saved_step'], 0)
            self.assertEqual(first['total_steps'], 10)

            next_frame.write_text('<VTKFile>\n</VTKFile>\n')
            self.assertEqual(run_console(project, run_id)['saved_step'], 5)
            with (directory / 'run.log').open('a') as log:
                log.write('[fem_run] done\n')
            (directory / 'status.json').write_text('{"state":"succeeded"}')
            final = run_console(project, run_id)
            self.assertIn('[fem_run] done', final['text'])
            self.assertNotIn('elapsed_seconds', final)

    def test_step_count_before_solver_logs_its_plan(self):
        with tempfile.TemporaryDirectory() as work:
            project = Path(work).resolve()
            run_id = 'a' * 32
            directory = project / 'runs' / run_id
            directory.mkdir(parents=True)
            log = directory / 'run.log'
            log.touch()
            for end, expected in ((1.05e-5, 11), (2e-7, 1), (1e-5, 10)):
                case = {'output': {'stem': 'result'}, 'time': {'dt': 1e-6, 't_end': end}}
                (directory / 'case.json').write_text(json.dumps(case))
                self.assertEqual(run_console(project, run_id)['total_steps'], expected)
            log.write_text('[fem_run] solver: steps=11\n')
            self.assertEqual(run_console(project, run_id)['total_steps'], 11)

    def test_console_tracks_completed_steps_between_frames(self):
        with tempfile.TemporaryDirectory() as work:
            project = Path(work).resolve()
            run_id = 'a' * 32
            directory = project / 'runs' / run_id
            directory.mkdir(parents=True)
            (directory / '.running').touch()
            (directory / 'case.json').write_text(json.dumps({'output': {'stem': 'result'},
                                                             'time': {'dt': 0.1, 't_end': 0.95}}))
            (directory / 'result_000000.vtu').write_text('<VTKFile>\n</VTKFile>\n')
            log = directory / 'run.log'
            log.write_text('[fem_run] progress: step=0/10 t=0.0000000000000000e+00\n'
                           '[fem_run] progress: step=7/10 t=7.0000000000000000e-01\n'
                           '[fem_run] progress: step=8/10 t=8.0000000000000000e-01')
            idle_since = time.time() - 6
            os.utime(log, (idle_since, idle_since))
            active = run_console(project, run_id)
            self.assertEqual(active['completed_step'], 7)
            self.assertEqual(active['total_steps'], 10)
            self.assertEqual(active['simulation_time'], 0.7)
            self.assertEqual(active['time_step'], 0.1)
            self.assertEqual(active['end_time'], 0.95)
            self.assertGreaterEqual(active['log_idle_seconds'], 6)
            self.assertNotIn('saved_step', active)

            with log.open('a') as stream:
                stream.write('\n[fem_run] progress: step=10/10 t=1.0000000000000000e+00\n')
            (directory / 'status.json').write_text('{"state":"succeeded"}')
            final = run_console(project, run_id)
            self.assertEqual(final['completed_step'], 10)
            self.assertEqual(final['simulation_time'], 1.0)
            self.assertNotIn('elapsed_seconds', final)
            self.assertNotIn('log_idle_seconds', final)


if __name__ == '__main__':
    unittest.main()
