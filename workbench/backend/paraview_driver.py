"""Startup script executed by the ParaView GUI, on its render thread."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import traceback

from paraview import simple as pv


REPRESENTATIONS = {'surface': 'Surface', 'edges': 'Surface With Edges',
                   'wireframe': 'Wireframe', 'points': 'Points'}
CAMERAS = {'isometric': ((3, 2, 3.2), (0, 1, 0)), 'top': ((0, 0, 1), (0, 1, 0)),
           'front': ((0, -1, 0), (0, 0, 1)), 'right': ((1, 0, 0), (0, 0, 1))}
TENSOR_COMPONENTS = ('XX', 'YY', 'ZZ', 'XY', 'YZ', 'XZ')


class Pane:
    def __init__(self, view, reader, palette):
        self.view = view
        self.source = reader
        self.display = pv.Show(reader, view)
        self.warp = None
        self.settings = {'palette': palette, 'representation': 'edges', 'deformation': 1,
                         'color_range': 'auto'}


class Viewer:
    def __init__(self, spec):
        pv._DisableFirstRenderCameraReset()
        if spec.get('state'):
            pv.LoadState(spec['state'])
            self.reader = next(source for source in pv.GetSources().values() if source.GetXMLName() == 'PVDReader')
            left = pv.GetRenderViews()[0]
        else:
            left = pv.GetActiveViewOrCreate('RenderView')
            path = Path(spec['pvd'])
            self.reader = pv.PVDReader(registrationName=path.name, FileName=str(path))
        self.reader.UpdatePipelineInformation()
        self.times = list(self.reader.TimestepValues)
        if not self.times:
            raise ValueError('The PVD series contains no saved frames.')
        self.animation = pv.GetAnimationScene()
        self.animation.UpdateAnimationUsingDataTimeSteps()
        self.layout = pv.GetLayout(left)
        self.panes = {'left': Pane(left, self.reader, 'Cool to Warm')}
        if spec['preset'] == 'shear':
            self.layout.SplitHorizontal(0, 0.5)
            right = pv.CreateView('RenderView')
            pv.AssignViewToLayout(view=right, layout=self.layout, hint=2)
            self.panes['right'] = Pane(right, self.reader, 'Viridis (matplotlib)')

        self.set_frame(spec['frame'])
        if spec['preset'] == 'shear':
            self.configure('left', {'field': 'MeanOdqvist', 'palette': 'Viridis (matplotlib)',
                                    'camera': 'top', 'color_range': [0, 0.035], **spec['view']})
            self.configure('right', {'field': 'Displacement', 'component': 'X', 'deformation': 10,
                                     'camera': 'top', 'color_range': [0, 0.02]})
            right = self.panes['right'].view
            for name in ('CameraPosition', 'CameraFocalPoint', 'CameraViewUp', 'CenterOfRotation'):
                setattr(right, name, list(getattr(left, name)))
            right.CameraParallelScale = left.CameraParallelScale
        else:
            cells = self.reader.CellData.keys()
            points = self.reader.PointData.keys()
            field = 'CauchyMises' if 'CauchyMises' in cells else 'Displacement' if 'Displacement' in points else 'solid'
            defaults = {'field': field}
            if not spec.get('state'):
                defaults['camera'] = 'isometric'
            self.configure('left', {**defaults, **spec['view']})
        pv.SetActiveView(left)
        pv.SetActiveSource(self.reader)
        pv.RenderAllViews()

    def frame_index(self, index):
        if index == -1:
            return len(self.times) - 1
        if not 0 <= index < len(self.times):
            raise ValueError(f'Frame {index} is unavailable. Use 0–{len(self.times) - 1} or -1 for the last frame.')
        return index

    def current_frame(self):
        current = self.animation.AnimationTime
        return min(range(len(self.times)), key=lambda index: abs(self.times[index] - current))

    def set_frame(self, index):
        time_value = self.times[self.frame_index(index)]
        self.animation.AnimationTime = time_value
        self.reader.UpdatePipeline(time_value)
        for pane in self.panes.values():
            pane.view.ViewTime = time_value
            if pane.settings.get('field') not in (None, 'solid') and pane.settings['color_range'] == 'auto':
                pane.source.UpdatePipeline(time_value)
                pane.display.RescaleTransferFunctionToDataRange(False, True)

    def array_info(self, field, association=None):
        sets = {'POINTS': self.reader.PointData, 'CELLS': self.reader.CellData}
        locations = [name for name, arrays in sets.items() if field in arrays.keys()]
        if association is None and len(locations) == 1:
            association = locations[0]
        if association not in locations:
            if len(locations) > 1:
                raise ValueError(f'Field {field!r} exists in point and cell data. Specify the association.')
            raise ValueError(f'Field {field!r} is not available in the requested data. Inspect the opened view.')
        return association, sets[association][field]

    def configure(self, name, options):
        if name not in self.panes:
            raise ValueError(f'The {name} panel is unavailable. Open the shear preset for two panels.')
        pane = self.panes[name]
        settings = {**pane.settings, **options}
        if 'field' in options and options['field'] != pane.settings.get('field'):
            for key, default in (('association', None), ('component', None), ('color_range', 'auto')):
                settings[key] = options.get(key, default)
        field = settings.get('field', 'solid')
        color = None
        if field != 'solid':
            association, array = self.array_info(field, settings.get('association'))
            components = array.GetNumberOfComponents()
            component = settings.get('component')
            if components == 1 and component is not None:
                raise ValueError(f'Field {field!r} is scalar.')
            names = TENSOR_COMPONENTS if components == 6 else tuple('XYZ'[:components])
            if component not in (None, 'Magnitude') and component not in names:
                raise ValueError(f'Field {field!r} has no {component} component. Use {", ".join(names)} or Magnitude.')
            # Use explicit component indices even if the VTK array has no component names.
            selection = str(names.index(component)) if component in names else 'Magnitude'
            color = (association, field) if components == 1 else (association, field, selection)
            settings['association'] = association
        scale = settings['deformation']
        source = self.reader
        if scale != 1:
            if 'Displacement' not in self.reader.PointData.keys():
                raise ValueError('Deformation scaling requires point data Displacement.')
            if pane.warp is None:
                pane.warp = pv.WarpByVector(registrationName=f'Shape scale ({name})', Input=self.reader)
                pane.warp.Vectors = ['POINTS', 'Displacement']
            # FEM writes coordinates X+u, so add (scale-1)u.
            pane.warp.ScaleFactor = scale - 1
            source = pane.warp
        source.UpdatePipeline(self.animation.AnimationTime)
        if pane.source != source:
            pane.display.SetScalarBarVisibility(pane.view, False)
            pv.Hide(pane.source, pane.view)
            pane.source = source
            pane.display = pv.Show(source, pane.view)
        if 'representation' in options or pane.display.Representation != REPRESENTATIONS[settings['representation']]:
            pane.display.Representation = REPRESENTATIONS[settings['representation']]
        if pane.display.Representation == 'Surface With Edges':
            pane.display.EdgeColor = [0.14, 0.19, 0.23]

        pane.display.SetScalarBarVisibility(pane.view, False)
        pv.ColorBy(pane.display, color, separate=True)
        if color is not None:
            transfer = pv.GetColorTransferFunction(field, pane.display, separate=True)
            if transfer.ApplyPreset(settings['palette'], True) is False:
                raise ValueError(f'ParaView has no colour preset {settings["palette"]!r}.')
            transfer.AutomaticRescaleRangeMode = 'Never'
            if settings['color_range'] == 'auto':
                pane.display.RescaleTransferFunctionToDataRange(False, True)
            else:
                transfer.RescaleTransferFunction(*settings['color_range'])
            pane.display.SetScalarBarVisibility(pane.view, True)
            bar = pv.GetScalarBar(transfer, pane.view)
            bar.Title = field if scale == 1 else f'{field} | shape ×{scale:g}'
            bar.ComponentTitle = (settings.get('component') or 'Magnitude') if len(color) == 3 else ''
            bar.Orientation = 'Horizontal'
            bar.WindowLocation = 'Lower Center'
            bar.ScalarBarLength = 0.58
        if 'camera' in options:
            self.set_camera(pane.view, options['camera'])
        pane.settings = settings

    @staticmethod
    def set_camera(view, camera):
        view.CameraParallelProjection = 1
        if camera != 'fit':
            direction, up = CAMERAS[camera]
            focal_point = list(view.CameraFocalPoint)
            view.CameraPosition = [value + offset for value, offset in zip(focal_point, direction)]
            view.CameraViewUp = list(up)
            view.InteractionMode = '2D' if camera != 'isometric' else '3D'
        view.ResetCamera()

    def status(self):
        frame = self.current_frame()
        return {'frame': frame, 'frames': len(self.times), 'time': self.times[frame],
                'fields': [{'name': field, 'association': association, 'components': arrays[field].GetNumberOfComponents()}
                           for association, arrays in (('POINTS', self.reader.PointData), ('CELLS', self.reader.CellData))
                           for field in arrays.keys()],
                'panes': {name: {**pane.settings, 'camera_position': list(pane.view.CameraPosition)}
                          for name, pane in self.panes.items()}}

    def update(self, spec):
        pane = spec['pane']
        if pane not in self.panes:
            raise ValueError(f'The {pane} panel is unavailable.')
        if spec['frame'] is not None:
            self.set_frame(spec['frame'])
        if spec['view']:
            self.configure(pane, spec['view'])
        pv.RenderAllViews()
        return self.status()

    def export(self, spec, directory, progress):
        destination = directory / spec['filename']
        if destination.parent != directory or destination.exists():
            raise ValueError('The export destination is unavailable.')
        target = self.layout if len(self.panes) > 1 else self.panes['left'].view
        resolution = [1200, 600] if len(self.panes) > 1 else [960, 720]
        if destination.suffix == '.png':
            pv.SaveScreenshot(str(destination), target, ImageResolution=resolution)
            return {'path': str(destination), 'frame': self.current_frame()}
        if destination.suffix != '.gif':
            raise ValueError('Unsupported export format.')
        ffmpeg = shutil.which('ffmpeg')
        if not ffmpeg:
            raise ValueError('GIF export requires ffmpeg.')
        first, last = self.frame_index(spec['first_frame']), self.frame_index(spec['last_frame'])
        if first > last:
            raise ValueError('The first frame must precede the last frame.')
        stride = spec.get('stride') or 1
        frames = list(range(first, last + 1, stride))
        if frames[-1] != last:
            frames.append(last)
        original = self.current_frame()
        progress('rendering', 0, len(frames))
        with tempfile.TemporaryDirectory(prefix='.animation-', dir=directory) as work:
            work = Path(work)
            try:
                for index, frame in enumerate(frames):
                    self.set_frame(frame)
                    pv.SaveScreenshot(str(work / f'{index:06d}.png'), target,
                                      ImageResolution=resolution, CompressionLevel=1)
                    progress('rendering', index + 1, len(frames))
            finally:
                self.set_frame(original)
                pv.RenderAllViews()
            animation = work / 'animation.gif'
            progress('encoding', len(frames), len(frames))
            process = subprocess.run([ffmpeg, '-nostdin', '-loglevel', 'error', '-filter_complex_threads', '1',
                                      '-framerate', str(spec['fps']), '-i', str(work / '%06d.png'),
                                      '-filter_complex', 'split[a][b];[a]palettegen[p];[b][p]paletteuse',
                                      '-loop', '0', str(animation)],
                                     capture_output=True, text=True, timeout=max(60, len(frames)))
            if process.returncode:
                raise ValueError(f'GIF export failed: {process.stderr.strip()}')
            animation.replace(destination)
        return {'path': str(destination), 'frames': frames, 'fps': spec['fps']}


def write_reply(path, data):
    pending = path.with_suffix('.tmp')
    pending.write_text(json.dumps(data, ensure_ascii=False), encoding='utf-8')
    pending.replace(path)


def start(session):
    spec = json.loads((session / 'startup.json').read_text(encoding='utf-8'))
    viewer = Viewer(spec)
    window = viewer.panes['left'].view.GetRenderWindow()
    interactor = window.GetInteractor()
    if interactor is None:
        raise RuntimeError('The ParaView render window has no GUI interactor.')
    busy = False

    def check_commands(caller, event):
        nonlocal busy
        if busy:
            return
        for request in session.glob('request-*.json'):
            busy = True
            reply = session / request.name.replace('request-', 'reply-', 1)
            progress_file = session / request.name.replace('request-', 'progress-', 1)

            def export_progress(phase, frames_done, total_frames):
                write_reply(progress_file, {'state': 'running', 'phase': phase, 'frames_done': frames_done,
                                            'total_frames': total_frames})

            try:
                command = json.loads(request.read_text(encoding='utf-8'))
                request.unlink()
                action = command['action']
                if action == 'status':
                    result = viewer.status()
                elif action == 'update':
                    result = viewer.update(command)
                elif action == 'export':
                    result = viewer.export(command, session.parent / 'visualization', export_progress)
                    if not Path(result['path']).is_file():
                        raise RuntimeError('ParaView did not create an export file.')
                else:
                    raise ValueError('Unknown ParaView command.')
                write_reply(reply, {'result': result})
            except Exception as error:
                traceback.print_exc()
                write_reply(reply, {'error': str(error)})
            finally:
                progress_file.unlink(missing_ok=True)
                busy = False

    interactor.AddObserver('TimerEvent', check_commands)
    if interactor.CreateRepeatingTimer(200) <= 0:
        raise RuntimeError('ParaView could not start the command timer.')
    write_reply(session / 'ready.json', {'result': {'pid': os.getpid(), 'export_jobs': True, **viewer.status()}})


session = Path(os.environ['FEM_WORKBENCH_VIEW_SESSION'])
try:
    start(session)
except Exception as error:
    traceback.print_exc()
    write_reply(session / 'ready.json', {'error': str(error)})
