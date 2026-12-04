"""Launch and command a ParaView window owned by a Workbench run."""

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import NamedTemporaryFile
from threading import RLock, Thread
import time
import uuid
import xml.etree.ElementTree as ET

from locale_messages import tr
from paraview_scene import make_state


LOCK = RLock()
ID = re.compile(r'[a-f0-9]{32}')
POINTER = '.paraview-session.json'
EXPORTS = '.paraview-exports'


def _read(path: Path) -> dict:
    return json.loads(path.read_text(encoding='utf-8'))


def _write(path: Path, data: dict) -> None:
    payload = json.dumps(data, ensure_ascii=False, allow_nan=False)
    with NamedTemporaryFile(dir=path.parent, mode='w', encoding='utf-8', delete=False) as stream:
        stream.write(payload)
        pending = Path(stream.name)
    try:
        pending.replace(path)
    finally:
        pending.unlink(missing_ok=True)


def latest_view_run(project: Path) -> str:
    try:
        return _read(project / POINTER)['run_id']
    except (OSError, KeyError, ValueError):
        raise ValueError(tr('Сначала откройте результат в ParaView из Workbench.',
                            'First open a result in ParaView from Workbench.')) from None


def _await_reply(path: Path, timeout: int, process: subprocess.Popen | None = None) -> dict:
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if path.is_file():
            reply = _read(path)
            if 'error' in reply:
                raise ValueError(reply['error'])
            return reply['result']
        if process is not None and process.poll() is not None:
            log = path.parent.parent / 'paraview.log'
            raise ValueError(tr(f'ParaView завершился при открытии. Журнал: {log}',
                                f'ParaView exited while opening. Log: {log}'))
        time.sleep(0.08)
    raise ValueError(tr('Окно ParaView ещё не ответило. Проверьте, открыто ли оно.',
                        'The ParaView window has not responded. Check that it is open.'))


def _write_preview(pvd: Path, frames: list[tuple[float, Path]]) -> None:
    vtk = ET.Element('VTKFile', type='Collection', version='0.1', byte_order='LittleEndian')
    collection = ET.SubElement(vtk, 'Collection')
    for timestep, path in frames:
        ET.SubElement(collection, 'DataSet', timestep=format(timestep, '.17g'), part='0',
                      file=os.path.relpath(path, pvd.parent))
    ET.ElementTree(vtk).write(pvd, encoding='utf-8', xml_declaration=True)


def _launch(run: Path, executable: str, args: list[str], extra_env: dict | None = None) -> tuple[subprocess.Popen, Path]:
    env = dict(os.environ)
    for key in ('FEM_GUI_TOKEN', 'FEM_GUI_AGENT_TOKEN', 'ZAI_API_KEY', 'PYTHONHOME', 'PYTHONPATH', 'LD_LIBRARY_PATH'):
        env.pop(key, None)
    # ParaView uses its own Python. Keep the uv service environment out of it.
    if virtual_env := env.pop('VIRTUAL_ENV', None):
        venv_bin = str(Path(virtual_env) / 'bin')
        env['PATH'] = os.pathsep.join(path for path in env.get('PATH', '').split(os.pathsep) if path != venv_bin)
    env.update(extra_env or {}, PYTHONNOUSERSITE='1')
    log_path = run / 'paraview.log'
    with log_path.open('ab') as log:
        process = subprocess.Popen([executable, *args], cwd=run,
                                   env=env, stdin=subprocess.DEVNULL, stdout=log,
                                   stderr=subprocess.STDOUT, start_new_session=True)
    Thread(target=process.wait, daemon=True).start()
    return process, log_path


def _launch_view(run: Path, directory: Path, pvd: Path, executable: str, *, scene: Path,
                 preset: str = 'result', frame: int = -1, view: dict | None = None) -> tuple[subprocess.Popen, Path]:
    spec = {'pvd': str(pvd), 'preset': preset, 'frame': frame, 'view': view or {}}
    if preset == 'result':
        make_state(pvd, scene)
        spec['state'] = str(scene)
    _write(directory / 'startup.json', spec)
    driver = Path(__file__).with_name('paraview_driver.py')
    # Workbench supplies the scene; a first-run welcome dialog can block the startup script.
    return _launch(run, executable, ['--disable-registry', '--script', str(driver)], {'FEM_WORKBENCH_VIEW_SESSION': str(directory)})


def open_preview(run: Path, frames: list[tuple[float, Path]], executable: str) -> dict:
    directory = run / f'.paraview-preview-{uuid.uuid4().hex}'
    directory.mkdir(mode=0o700)
    try:
        pvd = directory / 'preview.pvd'
        _write_preview(pvd, frames)
        process, log = _launch_view(run, directory, pvd, executable, scene=directory / 'scene.pvsm')
    except Exception:
        shutil.rmtree(directory)
        raise
    return {'pid': process.pid, 'pvd_path': str(pvd), 'log_path': str(log), 'frames': len(frames), 'time': frames[-1][0]}


def open_view(project: Path, run: Path, pvd: Path, executable: str, preset: str, frame: int, view: dict) -> dict:
    with LOCK:
        session_id = uuid.uuid4().hex
        directory = run / f'.paraview-{session_id}'
        directory.mkdir(mode=0o700)
        try:
            process, log_path = _launch_view(run, directory, pvd, executable, scene=run / 'scene.pvsm',
                                            preset=preset, frame=frame, view=view)
        except Exception:
            shutil.rmtree(directory)
            raise

        try:
            ready = _await_reply(directory / 'ready.json', 25, process)
        except ValueError as error:
            if process.poll() is None:
                process.terminate()
            raise ValueError(tr(f'{error} Журнал ParaView: {log_path}', f'{error} ParaView log: {log_path}')) from error
        pointer = {'run_id': run.name, 'session_id': session_id, 'pid': ready['pid']}
        _write(run / POINTER, pointer)
        _write(project / POINTER, pointer)
        return {**pointer, **ready, 'preset': preset, 'log_path': str(log_path)}


def _session(run: Path, session_id: str) -> Path:
    directory = run / f'.paraview-{session_id}'
    if not ID.fullmatch(session_id) or not directory.is_dir() or not directory.resolve().is_relative_to(run):
        raise ValueError(tr('Сеанс ParaView недоступен. Откройте результат снова.',
                            'The ParaView session is unavailable. Reopen the result.'))
    return directory


def _export_registry(run: Path) -> Path:
    directory = run / EXPORTS
    if not directory.resolve().is_relative_to(run):
        raise ValueError(tr('Каталог заданий экспорта недоступен.', 'The export job directory is unavailable.'))
    return directory


def _export_status(run: Path, job: dict) -> dict:
    session_id, job_id = job['session_id'], job['job_id']
    identity = {'run_id': run.name, 'session_id': session_id, 'job_id': job_id, 'total_frames': job['total_frames']}
    session = _session(run, session_id)
    try:
        reply = _read(session / f'reply-{job_id}.json')
    except FileNotFoundError:
        reply = None
    if reply is not None:
        if 'error' in reply:
            return {**identity, 'state': 'failed', 'error': reply['error']}
        return {**identity, 'state': 'succeeded', 'frames_done': job['total_frames'], **reply['result']}
    try:
        os.kill(job['pid'], 0)
    except OSError:
        return {**identity, 'state': 'failed',
                'error': tr('ParaView закрылся до завершения экспорта.', 'ParaView closed before the export finished.')}
    try:
        progress = _read(session / f'progress-{job_id}.json')
    except FileNotFoundError:
        return {**identity, 'state': 'queued', 'frames_done': 0}
    return {**identity, **progress}


def export_status(run: Path, job_id: str, wait_seconds: int) -> dict:
    if not isinstance(job_id, str) or not ID.fullmatch(job_id):
        raise ValueError(tr('Некорректный ID задания экспорта.', 'Invalid export job ID.'))
    try:
        job = _read(_export_registry(run) / f'{job_id}.json')
    except FileNotFoundError:
        raise ValueError(tr('Задание экспорта не найдено в этом прогоне.', 'Export job not found for this run.')) from None
    deadline = time.monotonic() + wait_seconds
    while True:
        status = _export_status(run, job)
        if status['state'] in ('succeeded', 'failed') or time.monotonic() >= deadline:
            return status
        time.sleep(0.2)


def _queue_gif(run: Path, session: Path, pointer: dict, arguments: dict, name: str) -> dict:
    ready = _read(session / 'ready.json')['result']
    if not ready.get('export_jobs'):
        raise ValueError(tr('Откройте результат заново из обновлённого Workbench перед экспортом GIF.',
                            'Reopen the result from the updated Workbench before exporting GIF.'))
    first, last = arguments['first_frame'], arguments['last_frame']
    if last == -1:
        last = ready['frames'] - 1
    if not 0 <= first <= last < ready['frames']:
        raise ValueError(tr('Выберите диапазон сохранённых кадров по порядку.',
                            'Choose an ordered range of saved frames.'))
    stride = arguments.get('stride') or 1
    arguments = {**arguments, 'stride': stride}
    intervals, remainder = divmod(last - first, stride)
    registry = _export_registry(run)
    registry.mkdir(exist_ok=True)
    for path in registry.glob('*.json'):
        job = _read(path)
        if job['session_id'] == pointer['session_id'] and job['options'] == arguments:
            status = _export_status(run, job)
            if status['state'] in ('queued', 'running'):
                return status

    job_id = uuid.uuid4().hex
    job = {'job_id': job_id, 'session_id': pointer['session_id'], 'pid': pointer['pid'],
           'options': arguments, 'total_frames': intervals + 1 + bool(remainder)}
    manifest = registry / f'{job_id}.json'
    _write(manifest, job)
    try:
        _write(session / f'request-{job_id}.json',
               {'action': 'export', **arguments, 'filename': f'{name}-{job_id[:8]}.gif'})
    except Exception:
        manifest.unlink(missing_ok=True)
        raise
    return _export_status(run, job)


def command_view(run: Path, action: str, arguments: dict) -> dict:
    with LOCK:
        try:
            pointer = _read(run / POINTER)
            session_id = pointer['session_id']
            if not isinstance(session_id, str) or not ID.fullmatch(session_id):
                raise ValueError()
            os.kill(pointer['pid'], 0)
        except (OSError, KeyError, TypeError, ValueError):
            raise ValueError(tr('Для этого прогона откройте ParaView из Workbench.',
                                'Open ParaView from Workbench for this run first.')) from None
        directory = _session(run, session_id)
        if action == 'export':
            fmt = arguments['format']
            name = arguments.get('name') or ('view' if fmt == 'png' else 'animation')
            export_dir = run / 'visualization'
            if not export_dir.resolve().is_relative_to(run):
                raise ValueError(tr('Каталог экспорта должен находиться внутри прогона.',
                                    'The export directory must be inside the run directory.'))
            export_dir.mkdir(exist_ok=True)
            if fmt == 'gif':
                return _queue_gif(run, directory, pointer, arguments, name)
            arguments = {**arguments, 'filename': f'{name}-{uuid.uuid4().hex[:8]}.{fmt}'}
        command_id = uuid.uuid4().hex
        request = directory / f'request-{command_id}.json'
        reply = directory / f'reply-{command_id}.json'
        _write(request, {'action': action, **arguments})
        try:
            result = _await_reply(reply, 110 if action == 'export' else 12)
            return {'run_id': run.name, 'session_id': session_id, **result}
        finally:
            request.unlink(missing_ok=True)
            reply.unlink(missing_ok=True)
