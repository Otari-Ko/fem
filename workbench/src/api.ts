import { invoke } from '@tauri-apps/api/core';
import { open } from '@tauri-apps/plugin-dialog';
import { storedLanguage, translate, type Language } from './language';

export type ReasoningEffort = 'low' | 'high' | 'max';
export type ZaiModel = { id: string; label: string; billing: 'free' | 'paid'; reasoning_efforts?: ReasoningEffort[] };
export const AGENT_PROTOCOL = 27;

export type Settings = {
  fem_root: string; solver: string; gmsh: string; paraview: string; dsh: string;
  last_project: string; model: string; language: Language; models: ZaiModel[];
  reasoning_effort?: ReasoningEffort;
  zai_key_source?: 'saved' | 'environment' | 'missing';
  agent_protocol?: number;
};
export type CadRefinement = { groups: string[]; size: number; distance: number };
export type CadMeshing = { mesh_size: number; refinements: CadRefinement[] };
export type Group = { id: string; name: string; dimension: number };
export type MeshSummary = {
  nodes: number; elements: number; groups: Group[]; types: Record<string, number>; bounds?: number[]; dimension?: 2 | 3;
  surface_partitions?: Record<string, string[]>;
  minimum_cell_inradius?: number;
  removable_surface_groups?: Record<string, string[]>;
  length_unit?: 'mm' | null;
};
export type Point = [number, number, number];
export type Preview = MeshSummary & {
  surface: { entity: number; groups: string[]; facets: Point[][]; volume_groups?: (string | null)[] }[];
  grain_orientations?: Record<string, [number, number, number]>;
};
export type Axis = 'x' | 'y' | 'z';
export type CoordinateProfile = { axis: Axis; origin: number; length: number };
export type Boundary = {
  kind: string; group?: string; fix?: string[]; value?: number | Point; amplitude?: string;
  H?: number[][]; tolerance?: number;
  coordinate_scale?: CoordinateProfile; _workbench_group?: string;
};
export type Amplitude =
  | { type: 'constant'; value: number }
  | { type: 'ramp'; t0: number; t1: number; v0: number; v1: number }
  | { type: 'one_minus_cos'; T: number }
  | { type: 'sine'; omega: number; phase: number; amp: number }
  | { type: 'table'; points: [number, number][] }
  | { type: 'sum'; curves: string[] }
  | { type: 'user'; params: { p_min: number; p_max: number; T: number; t_ramp: number } };
export type Case = {
  mesh: { path: string; density?: number; [key: string]: unknown };
  materials: Record<string, { type: string; params: Record<string, unknown> }>;
  boundary_conditions: { boundary: Boundary[]; amplitudes?: Record<string, Amplitude> };
  time: Record<string, unknown>; output: Record<string, unknown>; [key: string]: unknown;
};
export type GrainSizeDistribution =
  | { mode: 'mean_size'; monocrystallinity: number; mean_grain_fraction?: number; grain_count?: number | null }
  | { mode: 'bimodal'; large_grains: number; small_grains: number; large_volume_fraction?: number | null };
export type GrainConfiguration = {
  id: string; name: string; grain_count: number; seed: number | null;
  microstructure?: {
    settings: GrainSizeDistribution; largest_grain_fraction: number; large_grains: number; large_volume_fraction: number;
  };
};
export type Run = {
  run_id: string; revision?: number; partial?: boolean; state: 'queued' | 'running' | 'succeeded' | 'failed' | 'cancelled'; modified_at?: number;
  grain_configuration?: GrainConfiguration; batch_id?: string;
  log_path: string; pvd_path?: string; csv_path?: string; error?: string; preview_step?: number;
};
export type RunTimeEstimate = {
  sampled_steps: number; total_steps: number; sample_seconds: number; estimated_seconds: number;
};
export type RunConsole = {
  text: string; elapsed_seconds?: number; log_idle_seconds?: number;
  completed_step?: number; saved_step?: number; total_steps?: number;
  simulation_time?: number; end_time?: number; time_step?: number;
};
export type ChatItem = { kind: 'assistant' | 'user' | 'session' | 'tool' | 'result' | 'error'; text: string; title?: string; error?: boolean };
export type Tool = { name: string; description?: string };
export type Extension = {
  name: string; transport: 'stdio' | 'streamable-http'; args: string[]; command: string; url: string;
  tools?: Tool[]; enabled?: boolean;
};
export type ProjectLink = { name: string; path: string };
export type Project = ProjectLink & {
  preview_grain?: string | null; source?: string; revision: number; mesh: string | null; case: Case | null;
  undo_revision?: number | null;
  grain_configurations?: { active: string | null; items: GrainConfiguration[] };
  summary: MeshSummary | null; runs: Run[]; skills: { name: string; description: string }[];
  cad_meshing: CadMeshing | null;
  extensions: Extension[]; chat: { items: ChatItem[]; active: boolean };
};

export function api<T>(action: string, args: Record<string, unknown> = {}) {
  return invoke<T>('backend', { action, args, language: storedLanguage() });
}

async function requestLaunch<T>(key: string, signature: string, launch: (requestId: string) => Promise<T>) {
  const saved = localStorage.getItem(key);
  const [savedSignature, savedId] = saved?.split(':') ?? [];
  const requestId = savedSignature === signature && /^[a-f0-9]{32}$/.test(savedId ?? '')
    ? savedId
    : Array.from(crypto.getRandomValues(new Uint8Array(16)), (byte) => byte.toString(16).padStart(2, '0')).join('');
  const pending = `${signature}:${requestId}`;
  localStorage.setItem(key, pending);
  const result = await launch(requestId);
  if (localStorage.getItem(key) === pending) localStorage.removeItem(key);
  return result;
}

export function startProjectRun(project: string, revision: number) {
  return requestLaunch(`fem-workbench.start-run.${project}`, String(revision),
    (request_id) => api<Run>('start_run', { project, request_id }));
}

export function startProjectBatch(project: string, revision: number, configuration_ids: string[]) {
  return requestLaunch(`fem-workbench.start-grain-batch.${project}`, [revision, ...configuration_ids].join(','),
    (request_id) => api<{ batch_id: string; runs: Run[] }>('start_grain_batch', { project, revision, configuration_ids, request_id }));
}

export async function choosePath(kind: 'directory' | 'mesh' | 'case' | 'cad' | 'executable') {
  const filters = kind === 'mesh' ? [{ name: 'Gmsh', extensions: ['msh'] }]
    : kind === 'case' ? [{ name: 'FEM JSON', extensions: ['json'] }]
    : kind === 'cad' ? [{ name: 'FreeCAD / STEP', extensions: ['FCStd', 'fcstd', 'step', 'stp', 'STEP', 'STP'] }] : undefined;
  const titles = {
    directory: 'chooseDirectory', mesh: 'chooseMesh', case: 'chooseInputJson',
    cad: 'chooseCadFile', executable: 'chooseExecutable',
  } as const;
  return open({ title: translate(storedLanguage(), titles[kind]), multiple: false, directory: kind === 'directory', filters });
}
