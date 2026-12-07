# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3", "pyyaml==6.0.3"]
# ///

"""Local project service used by Tauri and the agent's project MCP adapter."""

from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import hashlib
import hmac
import json
import os
from pathlib import Path
import sys
import time

from locale_messages import tr, using_language
from agent import (current_turn_id, current_turn_run_id, import_skill, limit_failed_tool_retries,
                   probe_extension, read_chat, remember_turn_run, reset_chat, send_chat, set_extension, skills)
from cad_recipe import CadGrainSplit, FreeCadRecipe, InclusionMaterial
from freecad_model import create_freecad_model
from mesh_boundary import boundary_markers
from paraview_options import ExportOptions, ViewOptions
from project import (preview_grain, select_preview_grain, inspect_grain_texture, periodic_mesh, set_grain_texture, apply_boundary_conditions, cad_meshing, case_revisions, create_project, edit_active_mesh, estimate_run, generate_grain_configurations, grain_configurations, inspect_boundary_groups, list_runs, load_settings, mesh_data, mesh_dimensions, mesh_nodal_mass, mesh_preview, mesh_section,
                     open_project, open_result, orient_voxel_layers, paraview_command, preview_result, project_state, recent_projects, refine_cad_mesh, rename_surface_group,
                     rename_surface_groups, remove_grain_configuration, replace_input, restore_cad_surface_names, run_status, save_case, split_cad_grains,
                     save_settings, save_grain_configuration, save_zai_key, select_grain_configuration, saved_zai_key, set_grain_parameters, set_material_orientation, set_material_orientations, set_material_rotations,
                     start_grain_batch, start_run, stop_run, surface_catalog, undo_case, undo_revision, upsert_boundary, validate_case, within_project)
from results import analyze_field, analyze_probes, analyze_voxel_shear_patch, inspect_run, log_tail, run_console, run_plot_options, run_plot_series
from reference import project_reference
from zai_models import MODELS, REASONING_OUTPUT_TOKENS


AGENT_ACTIONS = {'select_preview_grain', 'inspect_grain_texture', 'inspect_periodic_rve', 'align_periodic_rve', 'set_grain_texture', 'inspect_case', 'mesh_nodal_mass', 'inspect_mesh_dimensions', 'list_case_revisions', 'undo_case', 'cube', 'generate_mesh', 'generate_cad_mesh', 'create_freecad_model', 'import_mesh', 'import_cad_mesh', 'refine_cad_mesh',
                 'subdivide_mesh', 'rename_surface_group', 'rename_surface_groups', 'restore_cad_surface_names', 'split_surface',
                 'remove_duplicate_surface_group',
                 'set_boundary', 'apply_boundary_conditions', 'save_case', 'orient_voxel_layers', 'split_cad_grains',
                 'list_grain_configurations', 'save_grain_configuration', 'generate_grain_configurations',
                 'select_grain_configuration', 'remove_grain_configuration', 'start_grain_batch',
                 'add_mesh_grains', 'repartition_mesh_grains', 'cut_mesh_sine',
                 'create_crystal_inclusion', 'set_grain_parameters', 'set_material_orientation', 'set_material_orientations', 'set_material_rotations',
                 'validate', 'start_run', 'run_status', 'project_reference', 'list_runs', 'inspect_run', 'analyze_probes',
                 'analyze_field', 'prepare_voxel_shear_patch', 'analyze_voxel_shear_patch',
                 'log_tail', 'open_result', 'paraview_status', 'paraview_update', 'paraview_export',
                 'paraview_export_status'}
AGENT_PROTOCOL = 27


def trimmed_mesh(project: Path, state: dict) -> dict | None:
    if not state['mesh']:
        return None
    summary = mesh_data(project, state)
    return {**{key: value for key, value in summary.items() if key != 'surface'}, **surface_catalog(project, state, summary)}


def snapshot(project: Path) -> dict:
    state = project_state(project)
    return {
        **state, 'grain_configurations': grain_configurations(state), 'path': str(project), 'summary': trimmed_mesh(project, state), 'undo_revision': undo_revision(state),
        'runs': list_runs(project), 'skills': skills(project), 'chat': read_chat(project),
        'preview_grain': preview_grain(project, state), 'cad_meshing': cad_meshing(project, state),
    }


class Service(ThreadingHTTPServer):
    daemon_threads = True

    def __init__(self, token: str):
        super().__init__(('127.0.0.1', 0), Handler)
        self.token = token
        self.endpoint = f'http://127.0.0.1:{self.server_port}/api'

    def agent_token(self, project: Path) -> str:
        return hmac.new(self.token.encode(), str(project).encode(), hashlib.sha256).hexdigest()

    def dispatch(self, action: str, args: dict, token: str):
        project = Path(args['project']).expanduser().resolve() if args.get('project') else None
        desktop = hmac.compare_digest(token, self.token)
        if not desktop and (project is None or action not in AGENT_ACTIONS or
                            not hmac.compare_digest(token, self.agent_token(project))):
            raise PermissionError(tr('Операция недоступна.', 'This operation is unavailable.'))
        if desktop:
            return self._dispatch(action, args, project, desktop)
        with limit_failed_tool_retries(project, action, args):
            return self._dispatch(action, args, project, desktop)

    def _dispatch(self, action: str, args: dict, project: Path | None, desktop: bool):
        if not desktop and action in ('run_status', 'analyze_voxel_shear_patch') and args.get('run_id') is None:
            run_id = current_turn_run_id(project)
            if run_id is None:
                raise ValueError(tr('В этом сообщении расчёт не запускался. Укажите точный run_id.',
                                    'No run was started in this turn. Pass the exact run_id.'))
            args = {**args, 'run_id': run_id}
        if action in ('settings', 'save_settings'):
            settings = load_settings() if action == 'settings' else save_settings(args['settings'])
            if action == 'save_settings' and 'zai_key' in args:
                save_zai_key(args['zai_key'])
            source = 'saved' if saved_zai_key() else 'environment' if os.environ.get('ZAI_API_KEY') else 'missing'
            return {**settings,
                    'zai_key_source': source,
                    'agent_protocol': AGENT_PROTOCOL,
                    'models': [{'id': id_, 'label': model['label'], 'billing': model['billing'],
                                'reasoning_efforts': list(REASONING_OUTPUT_TOKENS) if model['reasoning_required'] else []}
                               for id_, model in MODELS.items()]}
        if action == 'new_project':
            project = create_project(args.get('directory'), args['name'])
            save_settings({'last_project': str(project)})
            return snapshot(project)
        if action == 'recent_projects':
            return recent_projects()
        project = open_project(str(project) if project else '')
        if action == 'open_project':
            data = snapshot(project)
            save_settings({'last_project': str(project)})
            return data
        if action == 'project':
            return snapshot(project)
        if action == 'project_reference':
            return project_reference(args.get('topic', 'overview'), args.get('query', ''))
        if action == 'mesh_preview':
            return mesh_preview(project)
        if action == 'inspect_mesh_dimensions':
            return mesh_dimensions(project)
        if action == 'mesh_section':
            return mesh_section(project, args['mesh'])
        if action == 'mesh_nodal_mass':
            return mesh_nodal_mass(project, args.get('node_tag'))
        if action == 'mesh_boundary_markers':
            active_mesh = project_state(project)['mesh']
            if not active_mesh or active_mesh != args.get('mesh'):
                raise ValueError(tr('Сетка изменилась. Включите показ ГУ заново.',
                                    'The mesh has changed. Turn on boundary conditions again.'))
            path = within_project(project, active_mesh)
            return boundary_markers(path, path.stat().st_mtime_ns)
        if action == 'inspect_case':
            state = project_state(project)
            return {'case': state['case'], 'revision': state['revision'], 'mesh': trimmed_mesh(project, state),
                    'boundary_groups': inspect_boundary_groups(state), 'grain_configurations': grain_configurations(state),
                    'mesh_source': state.get('source'),
                    'preview_grain': preview_grain(project, state), 'cad_meshing': cad_meshing(project, state), 'runs': list_runs(project)[:3],
                    'undo_revision': undo_revision(state), 'last_action': state.get('_history', {}).get('action')}
        if action == 'list_case_revisions':
            return case_revisions(project, args.get('limit', 12), args.get('before_revision'))
        if action == 'undo_case':
            return undo_case(project, args['revision'], args.get('target_revision'))
        protect_cad = not desktop and args.get('replace_active_cad') is not True
        if action in ('cube', 'import_case', 'import_mesh'):
            if not desktop and action == 'import_mesh' and not Path(args['path']).is_absolute():
                args['path'] = str(project / args['path'])
            replace_input(project, action, args, protect_cad=protect_cad)
            return snapshot(project) if desktop else trimmed_mesh(project, project_state(project))
        if action == 'prepare_voxel_shear_patch':
            return replace_input(project, action, args, protect_cad=protect_cad)
        if action in ('generate_mesh', 'generate_cad_mesh'):
            protect_grain_mesh = protect_cad and args.get('replace_active_mesh') is not True
            return replace_input(project, action, args['recipe'], protect_cad=protect_cad,
                                 protect_grain_mesh=protect_grain_mesh)
        if action == 'create_freecad_model':
            return create_freecad_model(project, FreeCadRecipe.model_validate(args['recipe']))
        if action == 'import_cad_mesh':
            source = Path(args['path']).expanduser()
            options = {key: value for key, value in args.items() if key not in ('project', 'replace_active_cad')}
            return replace_input(project, action, {**options, 'path': str(project / source)}, protect_cad=protect_cad)
        if action == 'refine_cad_mesh':
            return refine_cad_mesh(project, args.get('refinements'), args['revision'], args.get('mesh_size'))
        if action == 'subdivide_mesh':
            return edit_active_mesh(project, args['revision'], 'subdivide', {})
        if action == 'split_surface':
            return edit_active_mesh(project, args['revision'], 'split_surface', args['partition'],
                                    preview=args.get('preview', False))
        if action == 'remove_duplicate_surface_group':
            return edit_active_mesh(project, args['revision'], action, {'group': args['group']})
        if action == 'split_cad_grains':
            return split_cad_grains(project, CadGrainSplit.model_validate(args['split']), args['revision'])
        if action == 'add_mesh_grains':
            return edit_active_mesh(project, args['revision'], 'add', args['parameters'])
        if action == 'repartition_mesh_grains':
            return edit_active_mesh(project, args['revision'], 'repartition', args['parameters'])
        if action == 'list_grain_configurations':
            state = project_state(project)
            return {**grain_configurations(state), 'revision': state['revision']}
        if action == 'save_grain_configuration':
            return save_grain_configuration(project, args['revision'], args['name'])
        if action == 'generate_grain_configurations':
            return generate_grain_configurations(project, args['revision'], args['count'], args.get('grain_count'),
                                                args['seed'], args['prefix'], args.get('randomize_orientations', False),
                                                args.get('distribution'))
        if action == 'select_grain_configuration':
            return select_grain_configuration(project, args['revision'], args['configuration_id'])
        if action == 'remove_grain_configuration':
            return remove_grain_configuration(project, args['revision'], args['configuration_id'])
        if action == 'start_grain_batch':
            return start_grain_batch(project, args['revision'], args['configuration_ids'], args.get('request_id'),
                                     chat_turn=None if desktop else current_turn_id(project))
        if action == 'cut_mesh_sine':
            return edit_active_mesh(project, args['revision'], 'cut', args['parameters'],
                                    preview=args.get('preview', False), reassign_references=args.get('reassign_references'))
        if action == 'create_crystal_inclusion':
            return edit_active_mesh(project, args['revision'], 'inclusion', args['shape'],
                                    inclusion_material=InclusionMaterial.model_validate(args['material']))
        if action == 'rename_surface_group':
            result = rename_surface_group(project, args['group'], args['name'], args['revision'])
            return snapshot(project) if desktop else result
        if action == 'rename_surface_groups':
            return rename_surface_groups(project, args['names'], args['revision'])
        if action == 'restore_cad_surface_names':
            return restore_cad_surface_names(project, args['revision'], args.get('previous_mesh'), preview=args.get('preview', True))
        if action == 'save_case':
            save_case(project, args['case'], args['revision'], split_orientation_tables=not desktop)
            return snapshot(project) if desktop else {'revision': project_state(project)['revision']}
        if action == 'select_preview_grain':
            return select_preview_grain(project, args['revision'], args.get('group'))
        if action == 'inspect_periodic_rve':
            return periodic_mesh(project, args.get('tolerance'))
        if action == 'align_periodic_rve':
            return periodic_mesh(project, args.get('tolerance'), align=True, revision=args['revision'])
        if action == 'inspect_grain_texture':
            return inspect_grain_texture(project)
        if action == 'set_grain_texture':
            return set_grain_texture(project, args['revision'], args.get('seed'), args.get('degrees'))
        if action == 'set_grain_parameters':
            return set_grain_parameters(project, args['revision'], args['group'], args.get('elastic_scale'), args.get('params'))
        if action == 'set_material_orientation':
            return set_material_orientation(project, args['revision'], args['material'], args['orientation'])
        if action == 'set_material_orientations':
            return set_material_orientations(project, args['revision'], args['orientations'])
        if action == 'set_material_rotations':
            return set_material_rotations(project, args['revision'], args['axis'], args['angles_deg'])
        if action == 'orient_voxel_layers':
            return orient_voxel_layers(project, args['layer_axis'], args['after_layer'], args['rotation_axis'],
                                       args['angle_rad'], args['revision'])
        if action == 'set_boundary':
            upsert_boundary(project, args, args.get('revision'))
            return snapshot(project) if desktop else {'group': args['group'], 'changed': True}
        if action == 'apply_boundary_conditions':
            return apply_boundary_conditions(project, args['revision'], args['conditions'], args.get('amplitudes', {}),
                                             args.get('mode', 'append'), replace_ids=args.get('replace_ids'))
        if action == 'validate':
            return validate_case(project, preflight=True)
        if action == 'estimate_run':
            return estimate_run(project)
        if action == 'start_run':
            result = start_run(project, args.get('request_id'), chat_turn=None if desktop else current_turn_id(project))
            if not desktop:
                remember_turn_run(project, result['run_id'])
            return result
        if action == 'stop_run':
            return stop_run(project, args['run_id'])
        if action == 'list_runs':
            limit = args.get('limit', 10)
            if type(limit) is not int or not 1 <= limit <= 50:
                raise ValueError(tr('Предел должен быть от 1 до 50.', 'The limit must be between 1 and 50.'))
            return [{key: run[key] for key in ('run_id', 'state', 'modified_at', 'grain_configuration', 'batch_id') if key in run}
                    for run in list_runs(project)[:limit]]
        if action == 'inspect_run':
            return inspect_run(project, args['run_id'], args.get('section', 'summary'))
        if action == 'log_tail':
            return log_tail(project, args['run_id'], args.get('lines', 30))
        if action == 'analyze_probes':
            return analyze_probes(project, args['run_id'], args.get('column', ''), args.get('x_column', 't'))
        if action == 'analyze_field':
            return analyze_field(project, args['run_id'], args.get('field', ''), args.get('frame', -1),
                                 args.get('component'), args.get('region_id'))
        if action == 'analyze_voxel_shear_patch':
            return analyze_voxel_shear_patch(project, args['run_id'])
        if action == 'run_status':
            status = run_status(project, args['run_id'])
            if args.get('wait'):
                limit = time.monotonic() + 22
                while status['state'] in ('running', 'queued') and time.monotonic() < limit:
                    time.sleep(2)
                    status = run_status(project, args['run_id'])
            return status
        if action == 'run_log':
            status = run_status(project, args['run_id'])
            with Path(status['log_path']).open('rb') as log:
                log.seek(max(0, os.fstat(log.fileno()).st_size - 100000))
                return log.read().decode(encoding='utf-8', errors='replace')
        if action == 'run_console':
            return run_console(project, args['run_id'])
        if action == 'run_plot_options':
            return run_plot_options(project, args['run_id'], args['source'])
        if action == 'run_plot_series':
            return run_plot_series(project, args['run_id'], args['source'], args['value'],
                                   args.get('x_column', 't'), args.get('component'), args.get('statistic', 'mean'))
        if action == 'preview_result':
            return preview_result(project, args['run_id'])
        if action == 'open_result':
            view = ViewOptions.model_validate(args.get('view', {})).model_dump(mode='json', exclude_none=True)
            return open_result(project, args.get('run_id'), args.get('preset', 'result'), args.get('frame', -1), view)
        if action == 'paraview_status':
            return paraview_command(project, 'status', args.get('run_id'), {})
        if action == 'paraview_update':
            pane, frame = args.get('pane', 'left'), args.get('frame')
            if pane not in ('left', 'right') or frame is not None and (type(frame) is not int or frame < -1):
                raise ValueError(tr('Укажите допустимую панель и номер кадра.',
                                    'Choose a supported panel and frame index.'))
            view = ViewOptions.model_validate(args.get('view', {})).model_dump(mode='json', exclude_none=True)
            return paraview_command(project, 'update', args.get('run_id'), {'pane': pane, 'frame': frame, 'view': view})
        if action == 'paraview_export':
            export = ExportOptions.model_validate(args['export']).model_dump(mode='json', exclude_none=True)
            return paraview_command(project, 'export', args.get('run_id'), export)
        if action == 'paraview_export_status':
            wait = args.get('wait_seconds', 15)
            if type(wait) is not int or not 0 <= wait <= 20 or not args.get('run_id'):
                raise ValueError(tr('Укажите ID прогона и ожидание от 0 до 20 секунд.',
                                    'Provide the run ID and a wait between 0 and 20 seconds.'))
            return paraview_command(project, 'export_status', args['run_id'],
                                    {'job_id': args['job_id'], 'wait_seconds': wait})
        if action == 'send_chat':
            send_chat(project, args['prompt'], args.get('group') or '', args.get('key') or '',
                      self.endpoint, self.agent_token(project))
            return True
        if action == 'reset_chat':
            reset_chat(project)
            return True
        if action == 'add_skill':
            return import_skill(project, args['folder'])
        if action in ('probe_mcp', 'add_mcp'):
            return probe_extension(project, args['spec'], save=action == 'add_mcp')
        if action == 'set_mcp':
            set_extension(project, args['name'], bool(args['enabled']))
            return True
        raise ValueError(tr('Неизвестная команда приложения.', 'Unknown application command.'))


class Handler(BaseHTTPRequestHandler):
    def log_message(self, format, *args):
        pass

    def do_POST(self):
        try:
            language = load_settings()['language']
        except (OSError, TypeError, ValueError):
            language = 'ru'
        with using_language(language):
            self.dispatch_post()

    def dispatch_post(self):
        code = 200
        try:
            if self.path != '/api':
                raise ValueError(tr('Неизвестный адрес.', 'Unknown address.'))
            length = int(self.headers.get('Content-Length', 0))
            if not 0 < length <= 2_000_000:
                raise ValueError(tr('Некорректный размер запроса.', 'Invalid request size.'))
            payload = json.loads(self.rfile.read(length))
            token = self.headers.get('Authorization', '').removeprefix('Bearer ')
            data = {'result': self.server.dispatch(payload['action'], payload.get('args', {}), token)}
        except Exception as error:
            code = 403 if isinstance(error, PermissionError) else 400
            data = {'error': str(error) or tr('Операцию выполнить не удалось.', 'The operation failed.')}
            if isinstance(error, BaseExceptionGroup):
                cause = error
                while isinstance(cause, BaseExceptionGroup) and cause.exceptions:
                    cause = cause.exceptions[0]
                if str(cause):
                    data['error'] = str(cause)
        body = json.dumps(data, ensure_ascii=False).encode()
        self.send_response(code)
        self.send_header('Content-Type', 'application/json; charset=utf-8')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)


if __name__ == '__main__':
    server = Service(os.environ['FEM_GUI_TOKEN'])
    print(server.server_port, flush=True)
    try:
        server.serve_forever()
    finally:
        server.server_close()
