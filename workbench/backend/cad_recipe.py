"""MCP schema for a single CAD solid built in one request."""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from locale_messages import tr


Vector = Annotated[list[float], Field(min_length=3, max_length=3)]
Name = Annotated[str, Field(pattern=r'^[A-Za-z][A-Za-z0-9_-]{0,47}$')]
SurfaceName = Annotated[str, Field(min_length=1, max_length=96, pattern=r'^[^"\\\x00-\x1f\x7f]+$')]
Axis = Literal['x', 'y', 'z']
Side = Literal['negative', 'positive']
Positive = Annotated[float, Field(gt=0)]


class CadModel(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)


SurfaceAxes = tuple[Axis, Axis]
SurfacePoint = tuple[float, float]
SurfaceCount = Annotated[int, Field(ge=1, le=12, strict=True)]


class SurfaceGrid(CadModel):
    kind: Literal['grid']
    axes: SurfaceAxes | None = None
    counts: tuple[SurfaceCount, SurfaceCount] = (2, 2)


class SurfaceCuts(CadModel):
    kind: Literal['cuts']
    axis: Axis
    positions: list[float] = Field(min_length=1, max_length=23)


class SurfaceCircle(CadModel):
    kind: Literal['circle']
    axes: SurfaceAxes
    center: SurfacePoint
    radius: Positive


class SurfaceLine(CadModel):
    kind: Literal['line']
    axes: SurfaceAxes
    start: SurfacePoint
    end: SurfacePoint


class SurfacePartition(CadModel):
    group: SurfaceName
    pattern: Annotated[SurfaceGrid | SurfaceCuts | SurfaceCircle | SurfaceLine, Field(discriminator='kind')]
    names: list[SurfaceName] | None = Field(default=None, min_length=2, max_length=24)

class RemoveDuplicateSurface(CadModel):
    group: SurfaceName


class Box(CadModel):
    op: Literal['box']
    id: Name
    origin: Vector
    size: Annotated[list[Positive], Field(min_length=3, max_length=3)]


class Cylinder(CadModel):
    op: Literal['cylinder']
    id: Name
    origin: Vector
    vector: Vector = Field(description='End minus start, including the cylinder length.')
    radius: Positive


class Sphere(CadModel):
    op: Literal['sphere']
    id: Name
    center: Vector
    radius: Positive


class Extrude(CadModel):
    op: Literal['extrude']
    id: Name
    points: list[Vector] = Field(min_length=3, max_length=64, description='Ordered planar vertices. Do not repeat the first vertex.')
    vector: Vector


class Fuse(CadModel):
    op: Literal['fuse']
    id: Name
    bodies: list[Name] = Field(min_length=2, max_length=32)


class Cut(CadModel):
    op: Literal['cut']
    id: Name
    body: Name
    tools: list[Name] = Field(min_length=1, max_length=32)


Operation = Annotated[Box | Cylinder | Sphere | Extrude | Fuse | Cut, Field(discriminator='op')]


class PlaneGroup(CadModel):
    kind: Literal['plane']
    name: Name
    axis: Axis
    at: float


class CylinderGroup(CadModel):
    kind: Literal['cylinder']
    name: Name
    axis: Axis
    center: list[float] = Field(min_length=2, max_length=2, description='Center in the other two coordinates in XYZ order. For axis z use [x,y].')
    radius: Positive
    span: tuple[float, float] | None = Field(default=None, description='Optional allowed axial interval [min,max].')


class SphereGroup(CadModel):
    kind: Literal['sphere']
    name: Name
    center: Vector
    radius: Positive


BoundaryGroup = Annotated[PlaneGroup | CylinderGroup | SphereGroup, Field(discriminator='kind')]


class CadRefinement(CadModel):
    groups: list[str] = Field(default_factory=list, max_length=128,
                              description='Physical surface group names. An empty list selects all CAD faces.')
    size: Positive = Field(description='Target element size on the selected faces, smaller than the global size.')
    distance: Positive = Field(description='Distance from the selected faces at which the global size is reached.')


Refinements = Annotated[list[CadRefinement], Field(max_length=32)]


class CadGrainSplit(CadModel):
    axis: Axis
    rotation_axis: Axis
    angle_rad: float
    at: float | None = None
    rotated_side: Side = 'positive'


class MeshGrains(CadModel):
    count: int = Field(ge=1, le=32)
    seed: int = 17


class MeanGrainSize(CadModel):
    mode: Literal['mean_size']
    mean_grain_fraction: float = Field(default=0.025, gt=0, le=0.5,
                                      description='Target volume of one fine grain as a fraction of the part when grain_count is omitted')
    monocrystallinity: float = Field(default=0, ge=0, le=1, description='0 for fine grains, 1 for a single crystal')
    grain_count: int | None = Field(default=None, ge=1, strict=True,
                                   description='Exact total grain count, including the dominant grain. Derives the fine-grain volume.')

    @model_validator(mode='after')
    def validate_count(self):
        if self.grain_count is not None and (self.grain_count == 1) != (self.monocrystallinity == 1):
            raise ValueError(tr('Одно зерно соответствует монокристалличности 100%. При меньшем значении нужно хотя бы два зерна.',
                                'One grain corresponds to 100% monocrystallinity. Lower values require at least two grains.'))
        return self


class BimodalGrains(CadModel):
    mode: Literal['bimodal']
    large_grains: int = Field(ge=1, strict=True)
    small_grains: int = Field(ge=1, strict=True)
    large_volume_fraction: float | None = Field(default=None, gt=0, lt=1,
                                                description='Combined volume fraction of all large grains')

    @model_validator(mode='after')
    def validate_sizes(self):
        if self.large_volume_fraction is not None and (
            self.large_volume_fraction <= self.large_grains / (self.large_grains + self.small_grains)
        ):
            raise ValueError(tr('Целевой объём одного крупного зерна должен превышать объём одного мелкого.',
                                'The target volume of one large grain must exceed the target volume of one small grain.'))
        return self

    def coarse_fraction(self) -> float:
        if self.large_volume_fraction is not None:
            return self.large_volume_fraction
        equal_share = self.large_grains / (self.large_grains + self.small_grains)
        return max(0.6, (1 + equal_share) / 2)


GrainSizeDistribution = Annotated[MeanGrainSize | BimodalGrains, Field(discriminator='mode')]


class ConfiguredMeshGrains(CadModel):
    seed: int = 17
    distribution: GrainSizeDistribution


class AddGrains(MeshGrains):
    volume_fraction: float | None = Field(default=None, gt=0, lt=1)
    fraction_tolerance: float = Field(default=0.005, gt=0, le=0.1)


class InclusionShape(CadModel):
    group: Name
    center: Vector
    radius: Positive


class CrystalParameters(CadModel):
    c11: float
    c12: float
    c44: Positive
    eta: Positive
    p: Positive
    h0: float = Field(ge=0)
    tau0: Positive
    taus: Positive
    q: float = Field(ge=0)

    @model_validator(mode='after')
    def check_parameter_order(self):
        if self.c11 <= self.c12:
            raise ValueError('c11 > c12')
        if self.taus <= self.tau0:
            raise ValueError('taus > tau0')
        return self


class InclusionMaterial(CadModel):
    name: Name
    params: CrystalParameters
    angles: Vector = Field(default_factory=lambda: [0., 0., 0.])


class SineCut(CadModel):
    axis: Axis
    along: Axis
    at: float
    amplitude: Positive
    wavelength: Positive
    keep: Side = 'negative'
    origin: float | None = None
    phase_rad: float = 0
    group: SurfaceName = 'sine_cut'


class CadMeshOptions(CadModel):
    mesh_size: Positive | None = None
    groups: list[BoundaryGroup] = Field(default_factory=list, max_length=48)
    refinements: Refinements = Field(default_factory=list)
    boundary_names: dict[str, SurfaceName] = Field(default_factory=dict)
    grain_split: CadGrainSplit | None = None
    grains: MeshGrains | None = Field(default=None, description='Partition the whole meshed solid into this many seeded, connected grains with irregular boundaries along the Hex8 faces.')


class CadRecipe(CadMeshOptions):
    steps: list[Operation] = Field(min_length=1, max_length=48)


Point2 = tuple[float, float]


class SketchLine(CadModel):
    kind: Literal['line']
    start: Point2
    end: Point2


class SketchArc(CadModel):
    kind: Literal['arc']
    start: Point2
    mid: Point2
    end: Point2


class SketchCircle(CadModel):
    kind: Literal['circle']
    center: Point2
    radius: Positive


SketchEdge = Annotated[SketchLine | SketchArc | SketchCircle, Field(discriminator='kind')]


class FreeCadSketch(CadModel):
    op: Literal['sketch']
    id: Name
    origin: Vector = Field(default_factory=lambda: [0, 0, 0])
    plane: Literal['xy', 'xz', 'yz'] = 'xy'
    edges: list[SketchEdge] = Field(min_length=1, max_length=64)


class FreeCadPad(CadModel):
    op: Literal['pad']
    id: Name
    sketch: Name
    vector: Vector


class FreeCadPocket(CadModel):
    op: Literal['pocket']
    id: Name
    body: Name
    sketch: Name
    vector: Vector


class FreeCadDrill(CadModel):
    op: Literal['drill']
    id: Name
    body: Name
    origins: list[Vector] = Field(min_length=1, max_length=16)
    vector: Vector
    radius: Positive
    through: bool = Field(default=False, description="For a through bore, each origin is a point on the axis and vector gives the direction. Extend both ends past the target body.")


class FreeCadDress(CadModel):
    op: Literal['fillet', 'chamfer']
    id: Name
    body: Name
    size: Positive
    edges: Literal['all'] | Annotated[list[Annotated[int, Field(ge=1)]], Field(min_length=1, max_length=96)]


FreeCadOperation = Annotated[Box | Cylinder | Sphere | Extrude | Fuse | Cut | FreeCadSketch | FreeCadPad |
                             FreeCadPocket | FreeCadDrill | FreeCadDress, Field(discriminator='op')]


class FreeCadRecipe(CadModel):
    steps: list[FreeCadOperation] = Field(min_length=1, max_length=48)
    result: Name | None = Field(default=None, description='Optional confirmation of the last step ID. The last feature is exported.')

    @model_validator(mode='after')
    def check_references(self):
        types = {}
        for step in self.steps:
            if step.id in types:
                raise ValueError(f'Duplicate step id: {step.id}')
            references = []
            if isinstance(step, Fuse):
                references.extend(step.bodies)
            if isinstance(step, (Cut, FreeCadPocket, FreeCadDrill, FreeCadDress)):
                references.append(step.body)
            if isinstance(step, Cut):
                references.extend(step.tools)
            for name in references:
                if name not in types or types[name] == 'sketch':
                    raise ValueError(f'{step.id}: expected an earlier solid feature {name}')
            if isinstance(step, (FreeCadPad, FreeCadPocket)) and types.get(step.sketch) != 'sketch':
                raise ValueError(f'{step.id}: expected an earlier sketch {step.sketch}')
            types[step.id] = step.op
        result = self.result or self.steps[-1].id
        if result != self.steps[-1].id or types[result] == 'sketch':
            raise ValueError('The last step must produce the final solid. Omit result or set it to the last step ID.')
        return self
