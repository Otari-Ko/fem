"""Build native FreeCAD features from a checked, declarative recipe."""

import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from cad_recipe import FreeCadRecipe
from freecad_import import freecad_command, run_freecad
from project import within_project, write_json


BUILD_MODEL = '''
import FreeCAD as App
import Part
import Sketcher
from itertools import product


def vector(values):
    return App.Vector(*values)


def point(values):
    return App.Vector(*values, 0)


def build_model(recipe):
    doc = App.newDocument('WorkbenchPart')
    objects = {}
    through_drill_axes = []

    def box(prop, name):
        feature = doc.addObject('Part::Box', name)
        feature.Length, feature.Width, feature.Height = prop['size']
        feature.Placement = App.Placement(vector(prop['origin']), App.Rotation())
        return feature

    def cylinder(prop, name):
        axis = vector(prop['vector'])
        if axis.Length == 0:
            raise ValueError('Cylinder direction must be nonzero')
        feature = doc.addObject('Part::Cylinder', name)
        feature.Radius, feature.Height = prop['radius'], axis.Length
        feature.Placement = App.Placement(vector(prop['origin']), App.Rotation(App.Vector(0, 0, 1), axis))
        return feature

    def sketch(prop, name):
        feature = doc.addObject('Sketcher::SketchObject', name)
        rotation = {'xy': App.Rotation(), 'xz': App.Rotation(App.Vector(1, 0, 0), 90),
                    'yz': App.Rotation(App.Vector(1, 1, 1), 120)}[prop['plane']]
        feature.Placement = App.Placement(vector(prop['origin']), rotation)
        for edge in prop['edges']:
            if edge['kind'] == 'circle':
                geometry = Part.Circle(point(edge['center']), App.Vector(0, 0, 1), edge['radius'])
            elif edge['kind'] == 'arc':
                geometry = Part.Arc(point(edge['start']), point(edge['mid']), point(edge['end']))
            else:
                geometry = Part.LineSegment(point(edge['start']), point(edge['end']))
            feature.addGeometry(geometry, False)
        return feature

    def extrude(base, direction, name):
        axis = vector(direction)
        if axis.Length == 0:
            raise ValueError('Extrusion direction must be nonzero')
        feature = doc.addObject('Part::Extrusion', name)
        feature.Base, feature.Dir, feature.Solid = base, axis, True
        return feature

    def cut(base, tools, name):
        for tool in tools:
            doc.recompute()
            volume = base.Shape.Volume
            feature = doc.addObject('Part::Cut', name)
            feature.Base, feature.Tool, feature.Refine = base, tool, True
            doc.recompute()
            if feature.Shape.isNull() or volume - feature.Shape.Volume <= max(1e-10, abs(volume) * 1e-12):
                raise ValueError('The cut removed no material. Check the tool position and depth.')
            base = feature
        return base

    def step(prop):
        op, name = prop['op'], 'Step_' + prop['id'].replace('-', '_')
        if op == 'box':
            return box(prop, name)
        if op == 'cylinder':
            return cylinder(prop, name)
        if op == 'sphere':
            feature = doc.addObject('Part::Sphere', name)
            feature.Radius = prop['radius']
            feature.Placement = App.Placement(vector(prop['center']), App.Rotation())
            return feature
        if op == 'sketch':
            return sketch(prop, name)
        if op == 'pad':
            return extrude(objects[prop['sketch']], prop['vector'], name)
        if op == 'extrude':
            base = doc.addObject('Part::Feature', name + '_profile')
            points = [vector(value) for value in prop['points']]
            base.Shape = Part.makePolygon([*points, points[0]])
            return extrude(base, prop['vector'], name)
        if op == 'fuse':
            feature = doc.addObject('Part::MultiFuse', name)
            feature.Shapes = [objects[id_] for id_ in prop['bodies']]
            feature.Refine = True
            return feature
        if op == 'cut':
            return cut(objects[prop['body']], [objects[id_] for id_ in prop['tools']], name)
        if op == 'pocket':
            return cut(objects[prop['body']], [extrude(objects[prop['sketch']], prop['vector'], name + '_tool')], name)
        if op == 'drill':
            body = objects[prop['body']]
            directions = [{**prop, 'origin': origin} for origin in prop['origins']]
            if prop['through']:
                axis = vector(prop['vector'])
                if axis.Length == 0:
                    raise ValueError('Drill direction must be nonzero')
                unit = axis * (1 / axis.Length)
                bounds = body.Shape.BoundBox
                intervals = ((bounds.XMin, bounds.XMax), (bounds.YMin, bounds.YMax), (bounds.ZMin, bounds.ZMax))
                projections = [App.Vector(*corner).dot(unit) for corner in product(*intervals)]
                components = point_list(unit)
                main_axis = max(range(3), key=lambda index: abs(components[index]))
                for origin in prop['origins']:
                    origin_vector = vector(origin)
                    intersections = [point_list(origin_vector + unit * ((coordinate - origin[main_axis]) / components[main_axis]))
                                     for coordinate in intervals[main_axis]]
                    through_drill_axes.append({'step': prop['id'], 'origin': origin, 'unit_direction': components,
                                               'bbox_plane_axis': 'XYZ'[main_axis], 'axis_at_bbox_planes': intersections})
                padding = prop['radius'] + 1
                low, high = min(projections) - padding, max(projections) + padding
                for direction in directions:
                    origin = vector(direction['origin'])
                    direction['origin'] = point_list(origin + unit * (low - origin.dot(unit)))
                    direction['vector'] = point_list(unit * (high - low))
            tools = [cylinder(direction, name + '_tool') for direction in directions]
            return cut(body, tools, name)
        body = objects[prop['body']]
        indices = range(1, len(body.Shape.Edges) + 1) if prop['edges'] == 'all' else prop['edges']
        if any(index > len(body.Shape.Edges) for index in indices):
            raise ValueError('An edge number is outside the input feature')
        feature = doc.addObject('Part::Fillet' if op == 'fillet' else 'Part::Chamfer', name)
        feature.Base = body
        feature.Edges = [(index, prop['size'], prop['size']) for index in indices]
        return feature

    try:
        for prop in recipe['steps']:
            try:
                feature = step(prop)
                feature.Label = prop['id']
                doc.recompute()
                if feature.Shape.isNull() or not feature.Shape.isValid():
                    raise ValueError('The feature is invalid. Check its profile, dimensions and intersections.')
                objects[prop['id']] = feature
            except Exception as error:
                raise ValueError(f"{prop['id']} ({prop['op']}): {error}") from error
        final = objects[recipe['steps'][-1]['id']]
        if len(final.Shape.Solids) != 1 or final.Shape.Volume <= 0:
            raise ValueError('The final feature must contain exactly one solid with positive volume')
        for obj in doc.Objects:
            obj.Visibility = obj == final
        doc.recompute()
        solid, = final.Shape.Solids
        solid.exportStep(str(work / 'model.step'))
        doc.saveAs(str(work / 'model.FCStd'))
        return {'through_drill_axes': through_drill_axes, **describe_shape(solid, len(objects), App.Version())}
    finally:
        App.closeDocument(doc.Name)


def point_list(value):
    return [value.x, value.y, value.z]


def describe_shape(shape, features, version):
    # The untrimmed surface bounds can include material outside an oblique cut.
    points, _ = shape.tessellate(0.001)
    coordinates = list(zip(*(point_list(p) for p in points)))
    bounds = [min(values) for values in coordinates] + [max(values) for values in coordinates]
    return {'units': 'mm', 'bounds': bounds,
            'volume_mm3': shape.Volume, 'face_count': len(shape.Faces), 'edge_count': len(shape.Edges),
            'features': features, 'freecad_version': '.'.join(version[:3]),
            'edges': [{'index': i, 'length': edge.Length, 'center': point_list(edge.CenterOfMass),
                       'endpoints': [point_list(vertex.Point) for vertex in edge.Vertexes]}
                      for i, edge in enumerate(shape.Edges[:96], 1)]}


try:
    report = build_model(json.loads((work / 'recipe.json').read_text(encoding='utf-8')))
except Exception as error:
    report = {'issue': str(error)}
(work / 'result.json').write_text(json.dumps(report), encoding='utf-8')
'''


def create_freecad_model(project: Path, recipe: FreeCadRecipe) -> dict:
    binary, snap_home = freecad_command()
    root = within_project(project, 'cad')
    root.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix='fem-workbench-freecad-', dir=snap_home) as external:
        work = Path(external)
        write_json(work / 'recipe.json', recipe.model_dump(mode='json', exclude_none=True))
        report = run_freecad(binary, work, BUILD_MODEL, timeout=55)
        if 'issue' in report:
            raise ValueError(report['issue'])
        destination = root / uuid4().hex
        with TemporaryDirectory(prefix='.model-', dir=root) as temporary:
            staging = Path(temporary)
            for name in ('recipe.json', 'model.FCStd', 'model.step'):
                shutil.copyfile(work / name, staging / name)
            write_json(staging / 'geometry.json', report)
            staging.rename(destination)
    return {'fcstd_path': str(destination / 'model.FCStd'), 'step_path': str(destination / 'model.step'),
            'recipe_path': str(destination / 'recipe.json'), **report}
