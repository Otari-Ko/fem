"""Read a saved FreeCAD solid using FreeCAD's console application."""

import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from locale_messages import tr


EXPORT_SOLID = """
import FreeCAD as App
import Part


def export_solid():
    doc = App.openDocument(str(work / 'source.FCStd'))
    try:
        # A hidden container also hides its children. Body tips and cut operands
        # belong to their resulting objects and must not be exported twice.
        hidden = set()
        pending = [obj for obj in doc.Objects if not obj.Visibility]
        while pending:
            obj = pending.pop()
            if obj not in hidden:
                hidden.add(obj)
                pending.extend(getattr(obj, 'Group', []))
        shapes = {}
        for obj in doc.Objects:
            if obj in hidden:
                continue
            shape = getattr(obj, 'Shape', None)
            if shape is not None and not shape.isNull() and shape.Solids:
                shapes[obj] = shape
        dependencies = {item for obj in shapes for item in obj.OutListRecursive}
        roots = [obj for obj in shapes if obj not in dependencies]
        if len(roots) != 1 or len(shapes[roots[0]].Solids) != 1:
            return {'issue': 'solid_count'}
        obj = roots[0]
        shape = Part.getShape(obj, transform=False)
        shape.Placement = obj.getGlobalPlacement().multiply(shape.Placement)
        solid, = shape.Solids
        if not solid.isValid():
            return {'issue': 'invalid_solid'}
        solid.exportBrep(str(work / 'geometry.brep'))
        return {}
    finally:
        App.closeDocument(doc.Name)


try:
    report = export_solid()
except Exception as error:
    report = {'issue': 'conversion', 'detail': str(error)}
(work / 'result.json').write_text(json.dumps(report), encoding='utf-8')
"""


def freecad_command() -> tuple[str, Path | None]:
    binary = next((path for name in ('FreeCADCmd', 'freecadcmd', '/snap/bin/freecad.cmd', 'freecad.cmd',
                                    'FreeCAD', 'freecad') if (path := shutil.which(name))), None)
    if binary is None:
        raise ValueError(tr('Для .FCStd нужна установленная FreeCAD. Можно также экспортировать деталь в STEP.',
                            'Opening .FCStd requires FreeCAD. You can also export the part as STEP.'))
    snap_home = Path.home() / 'snap/freecad/common' if Path(binary).parent == Path('/snap/bin') else None
    if snap_home is not None:
        snap_home.mkdir(parents=True, exist_ok=True)
    return binary, snap_home


def run_freecad(binary: str, work: Path, script: str, timeout: int) -> dict:
    code = f'import json\nfrom pathlib import Path\nwork = Path({str(work)!r})\n' + script
    environment = {name: value for name, value in os.environ.items()
                   if name not in ('FEM_GUI_TOKEN', 'FEM_GUI_AGENT_TOKEN', 'ZAI_API_KEY')}
    try:
        finished = subprocess.run([binary, '-c', '--safe-mode', '-u', str(work / 'user.cfg')],
                                  input=f'exec({code!r})\n', text=True, capture_output=True,
                                  cwd=work, env=environment, timeout=timeout)
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(tr('Превышено время выполнения операции FreeCAD.',
                              'The FreeCAD operation timed out.')) from error
    report_path = work / 'result.json'
    if finished.returncode or not report_path.is_file():
        raise RuntimeError(tr('Не удалось запустить консоль FreeCAD.', 'The FreeCAD console failed to run.'))
    return json.loads(report_path.read_text(encoding='utf-8'))


def export_freecad_solid(source: Path, destination: Path) -> None:
    binary, snap_home = freecad_command()
    with TemporaryDirectory(prefix='fem-workbench-', dir=snap_home) as temporary:
        work = Path(temporary)
        shutil.copyfile(source, work / 'source.FCStd')
        report = run_freecad(binary, work, EXPORT_SOLID, timeout=30)
        if report.get('issue') == 'solid_count':
            raise ValueError(tr('В документе FreeCAD должно быть одно видимое твёрдое тело.',
                                'The FreeCAD document must contain one visible solid.'))
        if report.get('issue') == 'invalid_solid':
            raise ValueError(tr('Геометрия тела в документе FreeCAD повреждена.',
                                'The solid in the FreeCAD document is invalid.'))
        intermediate = work / 'geometry.brep'
        if report.get('issue') or not intermediate.is_file():
            message = tr('Не удалось прочитать геометрию FreeCAD.', 'Could not read the FreeCAD geometry.')
            raise ValueError(f"{message} {report.get('detail', '')}".strip())
        shutil.copyfile(intermediate, destination)
