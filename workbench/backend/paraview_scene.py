"""Prepare a native ParaView state for the result selected in Workbench."""

import math
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np


from locale_messages import tr


def values(proxy: ET.Element, name: str, *items) -> None:
    prop = proxy.find(f"Property[@name='{name}']")
    if prop is None:
        return
    prop[:] = [ET.Element('Element', index=str(index), value=str(item)) for index, item in enumerate(items)]
    prop.set('number_of_elements', str(len(items)))


def _point_bounds(position: ET.Element | None, count: int):
    if position is None or position.get('format') != 'ascii' or count <= 0:
        return None
    try:
        coords = np.fromstring(position.text or '', sep=' ')
    except ValueError:
        return None
    if coords.size != count * 3 or not np.isfinite(coords).all():
        return None
    coords = coords.reshape((-1, 3))
    return coords.min(axis=0), coords.max(axis=0)


def has_finite_geometry(file: Path) -> bool:
    try:
        with file.open('rb') as stream:
            count = 0
            for event, node in ET.iterparse(stream, events=('start', 'end')):
                if event == 'start' and node.tag == 'Piece':
                    count = int(node.get('NumberOfPoints', '0'))
                elif event == 'end' and node.tag == 'Points':
                    # The solver writes the coordinates before cells and results.
                    return _point_bounds(node.find('DataArray'), count) is not None
    except (OSError, ValueError, ET.ParseError):
        pass
    return False


def frame_info(file: Path):
    try:
        piece = ET.parse(file).find('./UnstructuredGrid/Piece')
    except (OSError, ET.ParseError):
        return {}, {}, None
    if piece is None:
        return {}, {}, None
    cell_arrays = {element.get('Name'): element for element in piece.findall('./CellData/DataArray') if element.get('Name')}
    point_arrays = {element.get('Name'): element for element in piece.findall('./PointData/DataArray') if element.get('Name')}
    bounds = _point_bounds(piece.find('./Points/DataArray'), int(piece.get('NumberOfPoints', '0')))
    return cell_arrays, point_arrays, bounds


def value_range(array: ET.Element | None) -> tuple[float, float] | None:
    if array is None:
        return None
    if array.get('RangeMin') is not None and array.get('RangeMax') is not None:
        minimum, maximum = float(array.get('RangeMin')), float(array.get('RangeMax'))
    elif array.get('format') == 'ascii':
        data = np.fromstring(array.text or '', sep=' ')
        components = int(array.get('NumberOfComponents', '1'))
        if components > 1:
            data = np.linalg.norm(data.reshape((-1, components)), axis=1)
        finite = data[np.isfinite(data)]
        if not len(finite):
            return None
        minimum, maximum = float(finite.min()), float(finite.max())
    else:
        return None
    if not math.isfinite(minimum) or not math.isfinite(maximum):
        return None
    if minimum == maximum:
        pad = max(abs(minimum) * 0.0001, 1e-8)
        minimum, maximum = minimum - pad, maximum + pad
    return minimum, maximum


def make_state(pvd: Path, destination: Path) -> None:
    datasets = ET.parse(pvd).findall('./Collection/DataSet')
    if not datasets:
        raise ValueError(tr('В PVD нет кадров.', 'The PVD series contains no frames.'))
    datasets.sort(key=lambda dataset: float(dataset.get('timestep', 0)))
    times = list(dict.fromkeys(dataset.get('timestep', '0') for dataset in datasets))
    cells, points, bounds = frame_info(pvd.parent / datasets[-1].attrib['file'])
    field, association = 'CauchyMises', 1
    limits = value_range(cells.get(field))
    if limits is None:
        field, association = 'Displacement', 0
        limits = value_range(points.get(field))

    tree = ET.parse(Path(__file__).with_name('scene.pvsm'))
    state = tree.find('ServerManagerState')
    by_type = {proxy.get('type'): proxy for proxy in state.findall('Proxy')}
    reader = by_type['PVDReader']
    values(reader, 'FileName', pvd)
    values(reader, 'TimestepValues', *times)
    if cells or points:
        for prefix, arrays in (('Cell', cells), ('Point', points)):
            entries = [item for name in arrays for item in (name, 1)]
            values(reader, prefix + 'ArrayInfo', *entries)
            values(reader, prefix + 'ArrayStatus', *entries)
    scene = by_type['AnimationScene']
    keeper = by_type['TimeKeeper']
    view = by_type['RenderView']
    values(scene, 'AnimationTime', times[-1])
    values(scene, 'StartTime', times[0])
    values(scene, 'EndTime', times[-1])
    values(keeper, 'Time', times[-1])
    values(keeper, 'TimeRange', times[0], times[-1])
    values(keeper, 'TimestepValues', *times)
    values(view, 'ViewTime', times[-1])
    if bounds is not None:
        lower, upper = bounds
        center = (lower + upper) / 2
        span = max(float(np.max(upper - lower)), 1e-8)
        position = center + span * np.array([3.0, 2.0, 3.2])
        values(view, 'CameraPosition', *position)
        values(view, 'CameraFocalPoint', *center)
        values(view, 'CenterOfRotation', *center)
        values(view, 'CameraViewUp', 0, 1, 0)
        values(view, 'CameraParallelProjection', 1)
        values(view, 'CameraParallelScale', float(np.linalg.norm(upper - lower)) * 0.62)
    display = by_type['UnstructuredGridRepresentation']
    bar = by_type['ScalarBarWidgetRepresentation']
    values(display, 'ColorArrayName', '', '', '', association, field if limits else '')
    values(bar, 'Visibility', int(limits is not None))
    if limits is not None:
        lo, hi = limits
        values(bar, 'Title', field)
        values(bar, 'DataRangeMin', lo)
        values(bar, 'DataRangeMax', hi)
        lookup = by_type['PVLookupTable']
        values(lookup, 'RGBPoints', lo, .231373, .298039, .752941,
               (lo + hi) / 2, .865003, .865003, .865003, hi, .705882, .0156863, .14902)
        values(lookup, 'VectorMode', 0)
        opacity = lookup.find("Property[@name='ScalarOpacityFunction']/Proxy")
        if opacity is not None:
            for proxy in state.findall('Proxy'):
                if proxy.get('id') == opacity.get('value'):
                    values(proxy, 'Points', lo, 0, .5, 0, hi, 1, .5, 0)
                    break
    tree.write(destination, encoding='utf-8', xml_declaration=True)
