# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0"]
# ///

"""MCP access to the project selected in the desktop app."""

import json
import os
from typing import Annotated, Literal
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from mcp.server import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import ToolAnnotations
from pydantic import BaseModel, BeforeValidator, ConfigDict, Field, StrictFloat, model_validator

from cad_recipe import GrainSizeDistribution, AddGrains, Axis, BoundaryGroup, CadRecipe, FreeCadRecipe, InclusionMaterial, InclusionShape, MeshGrains, Positive, Refinements, Side, SineCut, SurfaceName, SurfacePartition
from paraview_options import ExportOptions, Frame, Pane, Preset, ViewOptions


mcp = MCPServer('fem-project')
READ_ONLY = ToolAnnotations(readOnlyHint=True, openWorldHint=False)
LOCAL = ToolAnnotations(destructiveHint=False, openWorldHint=False)
ReplaceActiveCad = Annotated[bool, Field(description='True only if the user explicitly requested replacing the active CAD part with different geometry.')]
ReplaceActiveMesh = Annotated[bool, Field(description='True only if the user explicitly requests a new mesh in place of the active mesh.')]


def _decode_recipe(value):
    return json.loads(value) if isinstance(value, str) else value


RecipeArgument = Annotated[CadRecipe, BeforeValidator(_decode_recipe)]
FreeCadRecipeArgument = Annotated[FreeCadRecipe, BeforeValidator(_decode_recipe)]
ReferenceTopic = Literal['index', 'overview', 'workbench', 'meshing', 'crystal_plasticity', 'case_setup',
                         'results', 'integrations', 'troubleshooting', 'verification']
OrientationVector = Annotated[list[StrictFloat], Field(min_length=3, max_length=3)]


class BungeOrientation(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    type: Literal['euler_bunge']
    angles: OrientationVector = Field(description='Bunge [phi1, Phi, phi2] in radians (Z-X-Z). Rotation about X uses [0, angle, 0].')


class CylindricalOrientation(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    type: Literal['cylindrical']
    axis: Literal['X', 'Y', 'Z', 'x', 'y', 'z'] | OrientationVector
    origin: OrientationVector | None = Field(default=None, description='A point on the axis. Omit for [0, 0, 0].')


MaterialOrientation = Annotated[BungeOrientation | CylindricalOrientation, Field(discriminator='type')]
MaterialOrientations = Annotated[dict[str, MaterialOrientation], BeforeValidator(_decode_recipe), Field(min_length=1)]
MaterialRotationAngles = Annotated[dict[str, StrictFloat], BeforeValidator(_decode_recipe), Field(min_length=1)]



class CoordinateScale(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    axis: Axis
    origin: StrictFloat = Field(default=0, description='Reference coordinate where the factor is zero, in mesh length units.')
    length: Positive = Field(description='Distance from origin to factor one, in mesh length units. The endpoint is origin + length.')


class SurfaceCondition(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    group: str | None = Field(default=None, min_length=1, description='One exact face name. Use either group or groups.')
    groups: list[Annotated[str, Field(min_length=1)]] | None = Field(
        default=None, min_length=1, description='Exact names of several faces receiving the same condition.')
    amplitude: str | None = Field(default=None, description='Name of the time curve multiplying this condition. Set it for both new and existing curves. Without this field the load is constant.')

    @model_validator(mode='after')
    def one_target_field(self):
        if (self.group is None) == (self.groups is None):
            raise ValueError('Specify either group or a nonempty groups list.')
        return self


class DisplacementCondition(SurfaceCondition):
    kind: Literal['dirichlet']
    fix: Annotated[list[Axis], Field(min_length=1)]
    value: StrictFloat | OrientationVector = 0
    coordinate_scale: CoordinateScale | None = None


class PressureCondition(SurfaceCondition):
    kind: Literal['pressure']
    value: StrictFloat


class PeriodicCondition(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    kind: Literal['periodic']
    H: Annotated[list[Annotated[list[StrictFloat], Field(min_length=2, max_length=3)]], Field(min_length=2, max_length=3,
        description='Displacement gradient, rows are displacement components, columns are reference coordinates. Square 2×2 in plane strain or 3×3 in 3D.')]
    amplitude: Annotated[str, Field(min_length=1)]
    tolerance: Positive | None = Field(default=None, description='Absolute pairing tolerance in mesh length units. Omit for the FEM default.')


BoundaryCondition = Annotated[DisplacementCondition | PressureCondition | PeriodicCondition, Field(discriminator='kind')]
AmplitudeDefinitions = Annotated[dict[str, dict], Field(description=(
    'New curves keyed by name. For 1 - cos(2*pi*t/T) use {"type":"one_minus_cos","T":0.001} '
    'with a positive finite period in simulation time units. Peak multiplier is 2 at T/2. A sum uses {"type":"sum","curves":["first","second"]} '
    'with at least two distinct existing or newly defined curve names. '
    'Use the sum name as the condition amplitude to add the curve values at each time.'
))]

def call(action: str, *, timeout: float = 48, **args):
    payload = json.dumps({'action': action, 'args': {'project': os.environ['FEM_GUI_PROJECT'], **args}}).encode()
    request = Request(os.environ['FEM_GUI_ENDPOINT'], data=payload, headers={
        'Authorization': 'Bearer ' + os.environ['FEM_GUI_AGENT_TOKEN'], 'Content-Type': 'application/json',
    })
    try:
        with urlopen(request, timeout=timeout) as response:
            return json.load(response)['result']
    except HTTPError as error:
        message = json.load(error).get('error', str(error))
        raise ToolError(message) from error
    except OSError as error:
        raise ToolError(f'Cannot reach the active FEM project: {error}') from error


@mcp.tool(annotations=READ_ONLY)
def inspect_case() -> dict:
    """List selectable mesh groups, geometry, materials and loads. mesh.length_unit is 'mm' for CAD imports with a known scale and null for unspecified units. mesh.surface_partitions maps old faces to their parts. mesh.removable_surface_groups maps unused duplicate labels to the groups covering them. boundary_groups lists logical editable loads as {id, groups:[face names], condition:{kind, value, ...}}. Use these IDs and the returned revision to edit or delete loads. One logical load can cover several faces."""
    return call('inspect_case')


@mcp.tool(annotations=READ_ONLY)
def inspect_mesh_dimensions() -> dict:
    """Measure the active mesh from the MSH file. Use for questions about mesh or part dimensions, bounding box, linear size, grid spacing, or element size. Returns X/Y/Z coordinate bounds and extents, min/median/max lengths of unique element edges measured between corner nodes, the minimum cell inradius on a mesh containing Tet4/Tri3, and the saved target size if available. A null length_unit means the physical unit is unspecified. No remeshing or calculation is performed."""
    return call('inspect_mesh_dimensions')


@mcp.tool(annotations=READ_ONLY)
def list_case_revisions(limit: Annotated[int, Field(ge=1, le=100)] = 12,
                        before_revision: Annotated[int, Field(ge=0)] | None = None) -> dict:
    """Find saved states for undo. Returns the current revision, its undo_revision, and recent revisions with their operation and changed JSON sections. Page to older states with before_revision."""
    return call('list_case_revisions', limit=limit, before_revision=before_revision)


@mcp.tool(annotations=LOCAL)
def undo_case(revision: Annotated[int, Field(ge=0)],
              target_revision: Annotated[int, Field(ge=0)] | None = None) -> dict:
    """Restore a saved case only when the user requests undo. Use the current revision from list_case_revisions or inspect_case. Omit target_revision for one undo step. Specify an exact saved target to restore its whole case, including mesh, CAD recipe, materials and boundary conditions. Reuses preserved files and also saves the state being replaced. Never remesh or import to undo subdivision."""
    return call('undo_case', revision=revision, target_revision=target_revision)


@mcp.tool(annotations=READ_ONLY)
def inspect_nodal_mass(node_tag: Annotated[int, Field(ge=1, le=2147483647)] | None = None) -> dict:
    """Return saved total mass and nodal mass range. Optionally inspect a Gmsh node tag. Uses HRZ integration or the explicit mesh.node_mass override."""
    return call('mesh_nodal_mass', node_tag=node_tag)


@mcp.tool(annotations=READ_ONLY)
def fem_reference(topic: ReferenceTopic = 'overview', query: Annotated[str, Field(max_length=400)] = '') -> dict:
    """Look up how FEM or Workbench works, its GUI, meshes, materials, loads, results and limits. Pass query in Russian or English to search, or topic='index' to list sections. Read-only and works with an empty case."""
    return call('project_reference', topic=topic, query=query)


@mcp.tool(annotations=LOCAL)
def generate_cube(side: float, divisions: int = 10, replace_active_cad: ReplaceActiveCad = False) -> dict:
    """Generate a Hex8 cube in the active FEM project, replacing its draft mesh. Side is the cube length; divisions are elements along each axis."""
    return call('cube', size=side, divisions=divisions, replace_active_cad=replace_active_cad)


@mcp.tool(annotations=LOCAL)
def prepare_voxel_shear_patch(revision: int, side: Positive, divisions: Annotated[int, Field(ge=1, le=28)],
                              region_count: Annotated[int, Field(ge=1, le=28, description='Number of regions requested. Use 3 for a three-region RVE, 1 for a single region.')],
                              layer_axis: Annotated[Axis, Field(description='Direction in which voxel layers are counted. Use the user-specified division axis, or x if unspecified. This is separate from the crystal rotation axis.')],
                              after_layers: Annotated[list[Annotated[int, Field(gt=0)]] | None,
                                                      Field(description='Pass the exact cut layers from the user request, for example [1,4]. Omit only if the positions were unspecified.')] = None,
                              replace_active_cad: ReplaceActiveCad = False) -> dict:
    """Prepare a regular Hex8 cube for the 2% simple-shear patch. Set region_count=3 immediately for a three-region RVE, even for the first homogeneous control. Use region_count=1 for a single requested region. If after_layers is omitted, the bands are approximately equal (3,4,3 layers on a 10-layer cube). Only specify after_layers to override the cut positions. Inspect the active case first. The same affine displacement covers all exterior faces, including left and right. Verify the returned number of regions before fem_start. Use set_material_rotations for the RVE on the same mesh after verifying the homogeneous control."""
    if region_count > divisions:
        raise ToolError('region_count cannot exceed divisions along the layer axis.')
    cuts = after_layers if after_layers is not None else [round(i * divisions / region_count) for i in range(1, region_count)]
    if len(cuts) != region_count - 1:
        raise ToolError('after_layers must contain exactly region_count minus one cut positions.')
    return call('prepare_voxel_shear_patch', timeout=110, revision=revision, size=side, divisions=divisions,
                after_layers=cuts, layer_axis=layer_axis, replace_active_cad=replace_active_cad)


@mcp.tool(annotations=LOCAL)
def generate_mesh(shape: Literal['box', 'cylinder', 'tube', 'plate_with_hole'], height: float,
                  length: float | None = None, width: float | None = None,
                  radius: float | None = None, inner_radius: float | None = None,
                  mesh_size: float | None = None, replace_active_cad: ReplaceActiveCad = False) -> dict:
    """Mesh a preset and replace the draft. Height is along Z. Box needs length and width. Cylinder needs radius. Tube needs radius and inner_radius. plate_with_hole takes length, width and radius for exactly one centered hole. For offset or multiple holes, flanges and gussets use generate_cad_mesh."""
    return call('generate_mesh', replace_active_cad=replace_active_cad, recipe={'shape': shape, 'length': length, 'width': width, 'height': height,
                'radius': radius, 'inner_radius': inner_radius, 'mesh_size': mesh_size})


@mcp.tool(annotations=LOCAL)
def generate_cad_mesh(recipe: RecipeArgument, replace_active_cad: ReplaceActiveCad = False,
                      replace_active_mesh: ReplaceActiveMesh = False) -> dict:
    """Build a new custom Hex8 mesh from an ordered CAD recipe. Cut cylinders for holes and spheres for pores. recipe.grains={count,seed} partitions the new mesh. For changing grain boundaries on an existing Hex8 mesh, use repartition_mesh_grains. Optional groups select planes, cylinders and spheres. Saves BREP, MSH and orientations."""
    return call('generate_cad_mesh', timeout=110, recipe=recipe.model_dump(mode='json', exclude_none=True),
                replace_active_cad=replace_active_cad, replace_active_mesh=replace_active_mesh)


@mcp.tool(annotations=LOCAL)
def generate_polycrystal(length: float, width: float, height: float, grains: int,
                         mesh_size: float | None = None, seed: int = 17, replace_active_cad: ReplaceActiveCad = False,
                         replace_active_mesh: ReplaceActiveMesh = False) -> dict:
    """Create a new 3D box of 2–32 Voronoi grains with Hex8 following faceted grain boundaries. This generates a new mesh and a default case. For dividing an existing cube into a total number of stair-step grains use repartition_mesh_grains. mesh_size is optional."""
    return call('generate_mesh', replace_active_cad=replace_active_cad, replace_active_mesh=replace_active_mesh,
                recipe={'shape': 'polycrystal', 'length': length, 'width': width,
                'height': height, 'grains': grains, 'mesh_size': mesh_size, 'seed': seed})


@mcp.tool(annotations=LOCAL)
def import_mesh(path: str, replace_active_cad: ReplaceActiveCad = False) -> dict:
    """Import the specified Gmsh .msh file, preserving physical regions and boundary groups. Material coverage applies to volume groups containing cells. Tet4/Tri3 use one-point reduced integration and a template time step sized from the smallest cell inradius, elastic stiffness and density. Hex8/Quad4 are also supported."""
    return call('import_mesh', path=path, replace_active_cad=replace_active_cad)


@mcp.tool(annotations=LOCAL)
def create_freecad_model(recipe: FreeCadRecipeArgument) -> dict:
    """Create an editable FreeCAD document for one solid. Load fem-freecad first. Operations use millimetres and reference earlier feature IDs. Returns FCStd, STEP, measured bounds, volume and edge indices. Then call import_cad_mesh with fcstd_path when the user asks for a mesh. The active case stays as it was until import."""
    return call('create_freecad_model', recipe=recipe.model_dump(mode='json', exclude_none=True), timeout=80)


@mcp.tool(annotations=LOCAL)
def import_cad_mesh(path: str, mesh_size: float | None = None, groups: list[BoundaryGroup] | None = None,
                    refinements: Refinements | None = None, replace_active_cad: ReplaceActiveCad = False) -> dict:
    """Mesh one solid from a user-specified FreeCAD .FCStd or STEP .step/.stp file. Optional mesh_size is in mm. Optional groups name planes and hole walls. Saves the source, BREP and Hex8 MSH and replaces the draft on success."""
    return call('import_cad_mesh', timeout=110, path=path, mesh_size=mesh_size, replace_active_cad=replace_active_cad,
                groups=[group.model_dump(mode='json', exclude_none=True) for group in groups or []],
                refinements=[rule.model_dump(mode='json') for rule in refinements or []])


@mcp.tool(annotations=LOCAL)
def refine_cad_mesh(revision: int, refinements: Refinements | None = None, mesh_size: Positive | None = None) -> dict:
    """Change the active CAD mesh size using its saved source. For a global size pass mesh_size and omit refinements to keep existing local rules. To edit local rules, pass the full list and omit mesh_size to keep the global size. Rules use groups (empty = all CAD faces), size and transition distance. An explicit [] clears the local rules. Preserves face names, grains, materials, loads and probes. Use revision from inspect_case."""
    rules = [rule.model_dump(mode='json') for rule in refinements] if refinements is not None else None
    return call('refine_cad_mesh', timeout=110, revision=revision, refinements=rules, mesh_size=mesh_size)


@mcp.tool(annotations=LOCAL)
def subdivide_mesh(revision: int) -> dict:
    """Split each existing Hex8 into eight smaller cells once, including on imported MSH meshes without CAD. Stays on the current cell geometry and keeps all groups, grain assignments, loads and probes. For an exact global target size on CAD use refine_cad_mesh(mesh_size=...). Use the revision from inspect_case."""
    return call('subdivide_mesh', timeout=110, revision=revision)


@mcp.tool(annotations=LOCAL)
def rename_surface_group(revision: int, group: SurfaceName, name: SurfaceName) -> dict:
    """Rename one existing physical face group using its exact name and revision from inspect_case. Updates its references in loads, probes, local refinement rules and the saved CAD recipe. Works on the current mesh without remeshing."""
    return call('rename_surface_group', revision=revision, group=group, name=name)


@mcp.tool(annotations=LOCAL)
def rename_surface_groups(revision: int, names: dict[SurfaceName, SurfaceName]) -> dict:
    """Rename several physical face groups in one edit. Pass names as a mapping from exact current group name to desired name. Supports name swaps and updates loads, probes and saved meshing settings. Use the revision from inspect_case."""
    return call('rename_surface_groups', revision=revision, names=names)

@mcp.tool(annotations=LOCAL)
def remove_duplicate_surface_group(revision: int, group: SurfaceName) -> dict:
    """Remove one unused duplicate face group from the active mesh when requested. Get its exact name from inspect_case.mesh.removable_surface_groups and use the current revision. Other groups must fully cover its facets. This preserves the geometry, nodes, elements, loads and probes. It creates an undoable revision."""
    return call('remove_duplicate_surface_group', revision=revision, group=group)


@mcp.tool(annotations=LOCAL)
def split_surface(revision: int, partition: SurfacePartition, preview: bool = False) -> dict:
    """Replace a selectable named 3D face with independently loadable subgroups. The source name leaves the face list, while existing BCs and probes on it retain full coverage. The solid, grains and volume mesh stay intact. Use revision from inspect_case. partition={group, pattern, names?}. A cross into four is pattern={kind:'grid'} or {kind:'grid', axes:['x','z'], counts:[2,2]} on ymax. Honor an explicitly named face. The top of a default cube is zmax. Grid count 1 leaves the axis undivided. Other patterns: {kind:'cuts',axis:'x',positions:[0.2,0.7]}; {kind:'circle',axes:['x','y'],center:[0.5,0.5],radius:0.3}; {kind:'line',axes:['x','y'],start:[0,0],end:[1,1]}. Child order is inside then outside for circles, right then left along the directed line, low to high with first axis outermost for grids. Parts use whole facet centers. Set preview=true to see counts without publishing."""
    return call('split_surface', revision=revision, partition=partition.model_dump(mode='json', exclude_none=True),
                preview=preview)


@mcp.tool(annotations=LOCAL)
def restore_cad_surface_names(revision: int, previous_mesh: str | None = None, preview: bool = True) -> dict:
    """Recover earlier face names on the current CAD mesh without remeshing. By default looks for the newest named mesh of the same saved CAD source in project history. Optionally select a previous project-relative inputs/.../mesh.msh. Compares CAD face memberships and rejects ambiguous matches. Preview lists the mapping without saving; set preview=false to apply an explicitly requested restoration. Use revision from inspect_case."""
    return call('restore_cad_surface_names', timeout=110, revision=revision, previous_mesh=previous_mesh, preview=preview)


@mcp.tool(annotations=LOCAL)
def split_cad_grains(revision: int, axis: Axis, rotation_axis: Axis, angle_rad: float, at: float | None = None,
                    rotated_side: Side = 'positive') -> dict:
    """Split the saved active CAD solid by axis=at before meshing (omit at for the midpoint). Creates two Hex8 crystal regions with shared interface nodes, exterior groups, and existing refinement. Uses the same crystal-plasticity material in both. The chosen side rotates from laboratory axes by angle_rad around rotation_axis; the other starts aligned to the laboratory. Use the revision from inspect_case."""
    split = {'axis': axis, 'at': at, 'rotation_axis': rotation_axis, 'angle_rad': angle_rad, 'rotated_side': rotated_side}
    return call('split_cad_grains', timeout=110, revision=revision, split=split)


@mcp.tool(annotations=LOCAL)
def repartition_mesh_grains(revision: int, count: Annotated[int, Field(ge=1, le=32, description='Total number of grains in the result, including the full volume.')], seed: int = 17) -> dict:
    """Partition all cells of the existing Hex8 mesh into exactly count connected grains, aiming for equal volumes. Whole cells give irregular stair-step interfaces. Use this for 'split this cube into three crystals' or 'make the current grain boundaries irregular'. This changes the grain assignment, preserves nodes, elements, face groups, BCs, loads, probes and time settings. Requires common crystal-plasticity properties. Orientations are retained for names that continue to exist; new names get seeded orientations. Return actual grain volumes. Use revision from inspect_case."""
    spec = MeshGrains(count=count, seed=seed)
    return call('repartition_mesh_grains', timeout=110, revision=revision, parameters=spec.model_dump(mode='json'))


@mcp.tool(annotations=READ_ONLY)
def list_grain_configurations() -> dict:
    """List saved microstructures for the current Hex8 mesh, active ID, and project revision."""
    return call('list_grain_configurations')


@mcp.tool(annotations=LOCAL)
def save_grain_configuration(revision: int, name: Annotated[str, Field(min_length=1, max_length=80)]) -> dict:
    """Save a named copy of the current grain layout and its material bindings and make it active."""
    return call('save_grain_configuration', revision=revision, name=name)


@mcp.tool(annotations=LOCAL)
def generate_grain_configurations(
    revision: int,
    count: Annotated[int, Field(ge=1, le=32, description='Number of additional microstructure configurations')],
    grain_count: Annotated[int | None, Field(ge=1, le=32, description='Exact total grains in each configuration')] = None,
    seed: int = 17,
    prefix: Annotated[str, Field(min_length=1, max_length=80)] = 'Конфигурация',
    randomize_orientations: bool = False,
    distribution: GrainSizeDistribution | None = None,
) -> dict:
    """Generate multiple reproducible grain layouts on the existing Hex8 mesh with unchanged nodes, elements,
    boundary groups, and loads. Save the source as the active baseline if needed. Increment the seed by one
    for each layout. Keep existing orientations by grain order by default. Use randomize_orientations
    only when the user also wants crystal orientations randomized. Specify either grain_count (roughly equal sizes)
    or distribution. Use mode=mean_size for monocrystallinity (0=fine, 1=monocrystal). Inside distribution pass
    grain_count for an exact total with the slider, or mean_grain_fraction to infer the count. The exact count
    includes the dominant grain. At 100% there is exactly one grain.
    Use mode=bimodal for exact numbers of large and small grains and their combined large volume fraction.
    Send fractions between 0 and 1 (50% means 0.5). The result reports actual mesh volumes. This does not start FEM."""
    return call('generate_grain_configurations', timeout=110, revision=revision, count=count,
                grain_count=grain_count, seed=seed, prefix=prefix, randomize_orientations=randomize_orientations,
                distribution=distribution.model_dump(mode='json') if distribution is not None else None)


@mcp.tool(annotations=LOCAL)
def select_grain_configuration(revision: int, configuration_id: str) -> dict:
    """Switch the current Hex8 mesh to a saved grain layout and its orientations. Keep the shared loads and time.
    Use the exact ID from list_grain_configurations."""
    return call('select_grain_configuration', revision=revision, configuration_id=configuration_id)


@mcp.tool(annotations=LOCAL)
def remove_grain_configuration(revision: int, configuration_id: str) -> dict:
    """Remove a named configuration using its ID. Keep existing FEM runs. Undo can restore the configuration."""
    return call('remove_grain_configuration', revision=revision, configuration_id=configuration_id)


@mcp.tool(annotations=LOCAL)
def start_grain_batch(revision: int, configuration_ids: Annotated[list[str], Field(min_length=1, max_length=32)]) -> dict:
    """Queue the specified saved grain configurations sequentially against the current shared case. Keep the
    active selection. Returns all run IDs and their configurations. For status pass the exact run_id to fem_status."""
    return call('start_grain_batch', timeout=110, revision=revision, configuration_ids=configuration_ids)


@mcp.tool(annotations=LOCAL)
def add_mesh_grains(revision: int, count: Annotated[int, Field(ge=1, le=32, description='Number of additional grains. Every existing grain also remains.')],
                    volume_fraction: float | None = None, seed: int = 17,
                    fraction_tolerance: float = 0.005) -> dict:
    """Grow 1–32 irregular connected grains inside the current Hex8 mesh. Each new grain targets volume_fraction of the entire current solid (e.g. 0.125). When omitted, the new grains share half the volume. Edits volume groups only. Retains the old grain names and orientations, existing element geometry, surfaces and BCs. Returns actual fractions and an orientation CSV. Use revision from inspect_case."""
    spec = AddGrains(count=count, volume_fraction=volume_fraction, seed=seed, fraction_tolerance=fraction_tolerance)
    return call('add_mesh_grains', timeout=110, revision=revision, parameters=spec.model_dump(mode='json', exclude_none=True))


@mcp.tool(annotations=LOCAL)
def create_crystal_inclusion(revision: int, shape: InclusionShape, material: InclusionMaterial) -> dict:
    """Create one spherical grain with its own FCC crystal-plasticity material in the active Hex8 mesh. shape has a new group name, center [x,y,z] and radius. material has a new name, calibrated params, and optional Bunge angles in radians. Ask for parameters if missing. Assigns whole cells by their centers, retaining the mesh, face groups and BCs. Density is shared. Use revision from inspect_case."""
    return call('create_crystal_inclusion', timeout=110, revision=revision, shape=shape.model_dump(mode='json'),
                material=material.model_dump(mode='json'))


@mcp.tool(annotations=LOCAL)
def cut_mesh_sine(revision: int, axis: Axis, along: Axis, at: float, amplitude: float, wavelength: float,
                  keep: Side = 'negative', group: SurfaceName = 'sine_cut', origin: float | None = None,
                  phase_rad: float = 0, preview: bool = False,
                  reassign_references: dict[SurfaceName, SurfaceName] | None = None) -> dict:
    """Trim Hex8 cells by axis = at + amplitude*sin(2*pi*(along-origin)/wavelength + phase_rad). Use revision from inspect_case. keep='negative' retains cells below the wave, 'positive' above it. The cut surface receives group. Use preview=true to list affected BCs and probes without saving. If any lose their group, request explicit authorization or follow an explicit instruction to move them, e.g. reassign_references={'zmax':'wave_top'}. Each mapping moves all affected BCs/probes of that group. Unresolved references prevent saving."""
    spec = SineCut(axis=axis, along=along, at=at, amplitude=amplitude, wavelength=wavelength, keep=keep,
                   group=group, origin=origin, phase_rad=phase_rad)
    return call('cut_mesh_sine', timeout=110, revision=revision, parameters=spec.model_dump(mode='json', exclude_none=True),
                preview=preview, reassign_references=reassign_references)


@mcp.tool(annotations=LOCAL)
def set_displacement(group: str, axes: list[str], value: float, amplitude: str = '') -> dict:
    """Add prescribed displacement to a named surface group, with axes chosen from x, y, z. Use value 0 for fixation. Optional amplitude is an existing name (for example ramp)."""
    return call('set_boundary', group=group, fix=axes, value=value, amplitude=amplitude)


@mcp.tool(annotations=LOCAL)
def apply_boundary_conditions(revision: int, conditions: list[BoundaryCondition], amplitudes: AmplitudeDefinitions | None = None,
                              mode: Literal['append', 'replace'] = 'append',
                              replace_ids: Annotated[list[Annotated[int, Field(ge=1)]], Field(min_length=1)] | None = None) -> dict:
    """Validate and save a set of FEM conditions atomically. Pass one item with groups:[faceA,faceB] to create one editable multi-face condition. For one face use group:face. Use the revision and IDs from inspect_case.boundary_groups in replace_ids to edit existing conditions. Change compatible conditions sharing prescribed displacements in the same call so the final laws agree at their shared nodes. Keep mode='append'. Send the full replacement conditions, retaining other fields. For explicit deletion provide replace_ids and conditions:[]. Without replace_ids the call adds conditions. For a requested replacement of the entire list use mode='replace' and omit replace_ids. Dirichlet supports fix and coordinate_scale. Positive pressure pushes inward on exterior facets. A periodic condition has H, a named amplitude and optional tolerance, applies to the whole cell without group, and requires matching opposite sides. Define {"type":"sum","curves":["first","second"]} in amplitudes for a pointwise curve sum. Set amplitude inside each dynamic condition. Conflicts leave the case unchanged."""
    return call('apply_boundary_conditions', revision=revision,
                conditions=[item.model_dump(mode='json', exclude_none=True, exclude_unset=True) for item in conditions],
                amplitudes=amplitudes or {}, mode=mode, replace_ids=replace_ids)


@mcp.tool(annotations=LOCAL)
def set_grain_parameters(revision: int, group: str, elastic_scale: StrictFloat | None = None,
                         params: dict[str, StrictFloat] | None = None) -> dict:
    """Edit one existing crystal grain. Use its exact volume group and revision from inspect_case. elastic_scale multiplies c11, c12 and c44 together (e.g. 0.88 for 12% less). params optionally sets absolute values of c11, c12, c44, tau0, taus, h0, eta, p or q after scaling. Preserves orientations, mesh, BCs and other grains. Splits a shared material and its orientation table when needed."""
    return call('set_grain_parameters', revision=revision, group=group, elastic_scale=elastic_scale, params=params)


@mcp.tool(annotations=LOCAL)
def select_preview_grain(revision: int, group: str | None = None) -> dict:
    """Highlight one physical grain and its initial crystal axes in the Workbench mesh viewport and section. Use its exact volume group name and revision from inspect_case. Pass null to clear. This changes only the preview selection. inspect_case returns preview_grain."""
    return call('select_preview_grain', revision=revision, group=group)


@mcp.tool(annotations=READ_ONLY)
def inspect_periodic_rve(tolerance: Positive | None = None) -> dict:
    """Check translation-only tiling on X, Y and Z for Tet4/Hex8. Matches nodes, facets and physical grain labels across seams, edges and corners. Uses the periodic BC tolerance when omitted. Returns per-axis counts, maximum gap and how many boundary coordinates need aligning. nonuniform_grains lists crossing crystals without a uniform Bunge frame, e.g. a cylindrical field. Report those when checking orientation continuity."""
    return call('inspect_periodic_rve', tolerance=tolerance)


@mcp.tool(annotations=LOCAL)
def align_periodic_rve(revision: int, tolerance: Positive | None = None) -> dict:
    """Align the matched periodic boundary nodes of the active cell in a project copy. Reject ambiguous pairs, different facet connectivity or grain labels and nonpositive element Jacobians. Retains loads, connectivity and orientations. No periodic BC is added."""
    return call('align_periodic_rve', revision=revision, tolerance=tolerance)


@mcp.tool(annotations=READ_ONLY)
def inspect_grain_texture() -> dict:
    """Read initial Bunge angles in degrees for each physical crystal grain. A null means the current orientation is not a uniform Bunge rotation."""
    return call('inspect_grain_texture')


@mcp.tool(annotations=LOCAL)
def set_grain_texture(revision: int, seed: Annotated[int, Field(ge=0, le=4294967295)] | None = None,
                      degrees: dict[str, OrientationVector] | None = None) -> dict:
    """Set one initial rotation per physical grain, also used by every translated copy. Supply either a seed for uniform random rotations or a complete mapping of grain names to Bunge (phi1,Phi,phi2) in DEGREES. For editing individual entries read inspect_grain_texture first. Keeps mesh and material constants."""
    return call('set_grain_texture', revision=revision, seed=seed, degrees=degrees)


@mcp.tool(annotations=LOCAL)
def set_material_orientation(revision: int, material: str, orientation: MaterialOrientation) -> dict:
    """Set orientation for an entire existing material. Use its exact name and revision from inspect_case. Example Bunge orientation: {type:'euler_bunge', angles:[0,0.1745329252,0]} for +10 degrees about X. Example cylindrical orientation: {type:'cylindrical', axis:'X', origin:[0,1.5,0]}. Replaces a previous orientation or CSV binding for this material. Returns the saved orientation."""
    return call('set_material_orientation', revision=revision, material=material,
                orientation=orientation.model_dump(mode='json', exclude_none=True))


@mcp.tool(annotations=LOCAL)
def set_material_orientations(revision: int, orientations: MaterialOrientations) -> dict:
    """Set exact Bunge triplets or cylindrical orientations of multiple named materials. Use the latest revision. For rotations specified about a laboratory axis, use set_material_rotations."""
    return call('set_material_orientations', revision=revision,
                orientations={name: spec.model_dump(mode='json', exclude_none=True) for name, spec in orientations.items()})


@mcp.tool(annotations=LOCAL)
def set_material_rotations(revision: int, axis: Axis, angles_deg: MaterialRotationAngles) -> dict:
    """Set absolute crystal rotations about the named laboratory axis in degrees, without changing mesh or BCs. Example: axis='z', angles_deg={'grain_0001':0,'grain_0002':15,'grain_0003':30}. The server performs the Bunge conversion. Pass the axis and degrees requested by the user."""
    return call('set_material_rotations', revision=revision, axis=axis, angles_deg=angles_deg)


@mcp.tool(annotations=LOCAL)
def apply_input_json(case_json: str, revision: int) -> dict:
    """Apply a complete FEM JSON using the revision from inspect_case. Keep the mesh path and unrelated fields. Tet4/Tri3 need reduced integration. mesh.node_mass overrides density with a positive mass per node. Set stability.enabled to enable per-step stops; courant, relaxation, hourglass, quasistatic and smooth_start are boolean checks (default true). Under 10 wave passages stops; 10 to below 30 warns. Use mesh.mass_from_dt=true for equal nodal shares of element masses fitted to dt (incompatible with node_mass). For a reduced Quad4/Hex8 hourglass stop, triple positive mesh.default_integration.hourglass only upon request. Choose only one positive time.damping (Wood) or time.mass_damping (central difference). Prefer set_grain_parameters for one grain or set_material_orientation for material orientation. In raw JSON, angles and file belong inside materials.<name>.orientation. A shared CSV can be repartitioned when it covers the combined groups exactly."""
    return call('save_case', case=json.loads(case_json), revision=revision)


@mcp.tool(annotations=LOCAL)
def orient_voxel_layers(layer_axis: Literal['x', 'y', 'z'], after_layer: int,
                        rotation_axis: Literal['x', 'y', 'z'], angle_rad: float, revision: int) -> dict:
    """Split a single-volume regular Hex8 mesh into exactly two bands once. For a new voxel shear patch with more bands, use prepare_voxel_shear_patch. Layer numbers start at 1 on the minimum side. With after_layer=5, layers 6 and above rotate by angle_rad around the laboratory rotation_axis, from identity. Inspect first."""
    return call('orient_voxel_layers', layer_axis=layer_axis, after_layer=after_layer, rotation_axis=rotation_axis,
                angle_rad=angle_rad, revision=revision)


@mcp.tool(annotations=READ_ONLY)
def validate_case() -> dict:
    """Check the active FEM case before running it, including material ownership, orientation CSV rows and BCs. With stability enabled, also run the solver preflight and return wave-passage warnings. A valid input does not guarantee numerical convergence."""
    return call('validate')


@mcp.tool(annotations=LOCAL)
def fem_start() -> dict:
    """Start the current FEM case once. A repeated call for the same revision in this chat turn returns that run. Save the returned run_id to check its status."""
    return call('start_run')


@mcp.tool(annotations=READ_ONLY)
def fem_status(run_id: str | None = None, wait: bool = True) -> dict:
    """Wait for the FEM run started most recently in this turn (call with no arguments). For an archived run pass its exact run_id. With wait=true wait briefly; if still running, check again. Success returns result paths."""
    return call('run_status', run_id=run_id, wait=wait)


@mcp.tool(annotations=READ_ONLY)
def analyze_voxel_shear_patch(run_id: str | None = None) -> dict:
    """Read final Cauchy stresses of the patch run started most recently in this turn (omit run_id). Pass the exact ID for an archived run. Returns six stress-component spreads for a homogeneous patch and XY ranges by mesh region. The homogeneous criterion does not apply to differently oriented grains."""
    return call('analyze_voxel_shear_patch', run_id=run_id)


@mcp.tool(annotations=READ_ONLY)
def list_fem_runs(limit: int = 10) -> list:
    """List recent run IDs and states in the active project, newest first. Use an exact run_id when analyzing results."""
    return call('list_runs', limit=limit)


@mcp.tool(annotations=READ_ONLY)
def inspect_fem_run(run_id: str, section: Literal['summary', 'mesh', 'materials', 'boundary_conditions',
                    'time', 'output', 'probes', 'stability'] = 'summary') -> dict:
    """Read the saved case for this run. For completed runs, summary can include step_count_summary from the solver log. Quote this text verbatim for actual steps and states, including for runs from older solver versions. Step 0 is the initial state. states_including_initial counts computed states. For saved VTU frames use the PVD frame count."""
    return call('inspect_run', run_id=run_id, section=section)


@mcp.tool(annotations=LOCAL)
def open_paraview(run_id: str | None = None, preset: Preset = 'result', frame: Frame = -1,
                  view: ViewOptions | None = None) -> dict:
    """Open the desktop ParaView window with the Workbench scene settings for a successful FEM run. Omit run_id for the latest successful run. result is a single view. shear is the single-cube/patch layout (left MeanOdqvist, right X displacement at 10× deformation). frame=-1 selects the last saved frame. view can set the initial field, palette, camera and more on the left."""
    return call('open_result', run_id=run_id, preset=preset, frame=frame,
                view=view.model_dump(mode='json', exclude_none=True) if view else {})


@mcp.tool(annotations=READ_ONLY)
def inspect_paraview(run_id: str | None = None) -> dict:
    """Inspect an open Workbench ParaView window. Omit run_id for the most recently opened one in this project. Returns the saved-frame index, available VTU fields with association and component counts, and both panels if present."""
    return call('paraview_status', run_id=run_id)


@mcp.tool(annotations=LOCAL)
def set_paraview_view(run_id: str | None = None, pane: Pane = 'left', frame: Frame | None = None,
                      view: ViewOptions | None = None) -> dict:
    """Change an already open ParaView window. Omit run_id for the latest opened window in this project. Change the frame for both panels, or set view options on the selected panel: field (exact VTU name or solid), association, component, palette, color_range, representation, camera, deformation."""
    return call('paraview_update', run_id=run_id, pane=pane, frame=frame,
                view=view.model_dump(mode='json', exclude_none=True) if view else {})


@mcp.tool(annotations=LOCAL)
def export_paraview(run_id: str | None = None, export: ExportOptions | None = None) -> dict:
    """Save a PNG of the current view or start one GIF export job. GIF defaults to all saved frames (stride=1) and returns a job_id immediately. Poll wait_paraview_export with the returned run_id and job_id until succeeded or failed. The completed GIF path is returned by that tool. Omit run_id for the latest opened window."""
    return call('paraview_export', timeout=120, run_id=run_id,
                export=(export or ExportOptions()).model_dump(mode='json', exclude_none=True))


@mcp.tool(annotations=READ_ONLY)
def wait_paraview_export(run_id: str, job_id: str, wait_seconds: Annotated[int, Field(ge=0, le=20)] = 15) -> dict:
    """Wait briefly for an existing GIF export. Reuse its exact run_id and job_id. A queued or running state includes progress and requires another check. Succeeded returns the final path, exported frame indices and FPS. Failed returns the error."""
    return call('paraview_export_status', timeout=25, run_id=run_id, job_id=job_id, wait_seconds=wait_seconds)


@mcp.tool(annotations=READ_ONLY)
def read_fem_log(run_id: str, lines: int = 30) -> dict:
    """Read the tail of the solver log for a run including failed runs. Max 100 lines."""
    return call('log_tail', run_id=run_id, lines=lines)


@mcp.tool(annotations=READ_ONLY)
def analyze_probes(run_id: str, column: str = '', x_column: str = 't') -> dict:
    """Analyze the probes CSV of a successful run. Omit column to list columns and time range. Otherwise returns first, last, min, max, signed absolute peak and trapezoidal integral. Rows count saved samples, including step 0 when present."""
    return call('analyze_probes', run_id=run_id, column=column, x_column=x_column)


@mcp.tool(annotations=READ_ONLY)
def analyze_field(run_id: str, field: str = '', frame: int = -1,
                  component: int | None = None, region_id: int | None = None) -> dict:
    """Load fem-field-results first. Use exact VTU array names, for example CauchyMises for JSON von_mises. Omit field to list arrays. Frame -1 is the last saved frame. Returns the frame index, time, solver step when known, and unweighted field statistics. Optional component and region_id select a component or grain."""
    return call('analyze_field', run_id=run_id, field=field, frame=frame, component=component, region_id=region_id)


if __name__ == '__main__':
    mcp.run(transport='stdio')
