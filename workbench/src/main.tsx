import { useEffect, useId, useMemo, useRef, useState } from 'react';
import { createRoot } from 'react-dom/client';
import { Activity, Box, Braces, Check, CircleAlert, FileBox, FileInput, FolderOpen, Folders, Layers3,
  LoaderCircle, MessageSquare, PanelLeftClose, Pencil, Play, Plus, RefreshCw, ScanLine, Settings2, SplitSquareHorizontal, Square, Timer, Trash2, Undo2, X } from 'lucide-react';
import { AGENT_PROTOCOL, api, choosePath, startProjectBatch, startProjectRun, type Amplitude, type Boundary, type CadRefinement, type GrainSizeDistribution, type Preview, type Project, type Run, type RunTimeEstimate, type Settings } from './api';
import MeshView from './MeshView';
import PeriodicRve from './PeriodicRve';
import Dropdown from './Dropdown';
import AmplitudeEditor from './AmplitudeEditor';
import { updateCurve, updateCurveReference, type CurveChange } from './curveEditing';
import { boundaryRows } from './boundaryRows';
import InclusionEditor from './InclusionEditor';
import FacePartition from './FacePartition';
import GrainConfigurations from './GrainConfigurations';
import JsonEditor from './JsonEditor';
import ProjectsPanel from './ProjectsPanel';
import { ParameterField, ParameterLabel } from './ParameterHelp';
import { stabilityMessage, LanguageContext, languageUi, rememberLanguage, storedLanguage, translate, useLanguage } from './language';
import { Chat, ExtensionsPanel, Modal, Properties, Runs, SettingsPanel, type Action } from './Panels';
import './styles.css';

type View = 'mesh' | 'json' | 'runs';
type Dialog = 'new' | 'cube' | 'cad' | 'refinement' | 'settings' | 'extensions' | 'amplitude' | 'inclusion' | 'grains' | 'grain-configurations' | 'periodic-rve' | null;
type GroupMenuPosition = { groups: string[]; x: number; y: number; revision: number; project: string };
type FaceTarget = { group: string; revision: number; project: string };

function formatRunDuration(seconds: number, locale: string) {
  const units = [['day', 86400], ['hour', 3600], ['minute', 60]] as const;
  const [unit, scale] = units.find(([, size]) => seconds >= size) ?? ['second', 1];
  return new Intl.NumberFormat(locale, { style: 'unit', unit, unitDisplay: 'short',
    maximumSignificantDigits: 2 }).format(seconds / scale);
}

function App() {
  const [language, setLanguage] = useState(storedLanguage);
  const { t, number, dateLocale } = languageUi(language);
  const [settings, setSettings] = useState<Settings>();
  const [project, setProject] = useState<Project>();
  const [preview, setPreview] = useState<Preview | null>(null);
  const [selected, select] = useState('');
  const [boundaryTargets, setBoundaryTargets] = useState<string[]>();
  const [boundaryFocus, setBoundaryFocus] = useState<number[]>([]);
  const [view, setView] = useState<View>('mesh');
  const [projectsOpen, setProjectsOpen] = useState(false);
  const [showBoundary, setShowBoundary] = useState(false);
  const [caseSettingsHost, setCaseSettingsHost] = useState<HTMLDivElement | null>(null);
  const [chatOpen, setChatOpen] = useState(true);
  const chatToggle = useRef<HTMLButtonElement>(null);
  const snapshotVersion = useRef(0);
  const focusWrites = useRef(Promise.resolve());
  const savingFocus = useRef(0);
  const [dialog, setDialog] = useState<Dialog>(null);
  const [curveChange, setCurveChange] = useState<CurveChange>();
  const [editedCurve, setEditedCurve] = useState<{ name: string; curve: Amplitude }>();
  const [groupMenu, setGroupMenu] = useState<GroupMenuPosition>();
  const [renameTarget, setRenameTarget] = useState<FaceTarget>();
  const [partitionTarget, setPartitionTarget] = useState<FaceTarget>();
  const [pending, setPending] = useState('');
  const [stoppingRun, setStoppingRun] = useState(false);
  const [timeEstimate, setTimeEstimate] = useState<{ path: string; revision: number; seconds: number }>();
  const [message, setMessage] = useState<{ text: string; error: boolean }>();
  const [launching, setLaunching] = useState(true);
  const projectName = project?.name;
  const estimatedTime = timeEstimate && timeEstimate.path === project?.path && timeEstimate.revision === project.revision
    ? formatRunDuration(timeEstimate.seconds, dateLocale) : undefined;
  const estimating = pending === 'estimate_run';
  const browseProjects = projectsOpen || !project;
  const cadSource = /\.(fcstd|step|stp)$/i.test(project?.source ?? '') ? project?.source : undefined;
  const path = project?.path;
  const mesh = project?.mesh;
  const materials = JSON.stringify(project?.case?.materials);
  const boundaryJson = JSON.stringify(project?.case?.boundary_conditions?.boundary ?? []);
  const boundaries = useMemo(() => JSON.parse(boundaryJson) as Boundary[], [boundaryJson]);
  const focusedBoundaries = useMemo(() => boundaryFocus.flatMap((index) => boundaries[index] ?? []), [boundaries, boundaryFocus]);
  const highlightedGroups = useMemo(() => focusedBoundaries.length
    ? [...new Set(focusedBoundaries.flatMap(({ group }) => group ? [group] : []))]
    : boundaryTargets ?? (selected ? [selected] : []), [focusedBoundaries, boundaryTargets, selected]);
  const latest = project?.runs[0];
  const activeRun = project?.runs.find((run) => run.state === 'running');
  const batchBusy = project?.runs.some((run) => run.state === 'queued') ?? false;
  const activeConfiguration = project?.grain_configurations?.items.find((item) => item.id === project.grain_configurations?.active);
  const hex8Count = project?.summary?.types['Hexahedron 8'] ?? 0;
  const canSubdivide = hex8Count > 0 && hex8Count === project?.summary?.elements;
  const materialModels = Object.values(project?.case?.materials ?? {});
  const canRepartition = canSubdivide && materialModels.length > 0
    && materialModels.every(({ type }) => type === 'crystal_plasticity');

  function show(text: string, error = false) { setMessage({ text, error }); }
  function activate(next: Project) {
    setGroupMenu(undefined); setRenameTarget(undefined); setPartitionTarget(undefined);
    setCurveChange(undefined);
    setShowBoundary(false);
    setBoundaryTargets(undefined);
    setBoundaryFocus([]);
    setProject(next); setPreview(null); select(''); setView('mesh'); setProjectsOpen(false);
  }
  function navigate(next: View) {
    setView(next); setProjectsOpen(false);
  }
  function toggleGroup(group: string) {
    setBoundaryFocus([]);
    setBoundaryTargets((current) => current?.length === 0 ? undefined : current);
    select((current) => current === group ? '' : group);
  }
  function selectMeshGroup(group: string, hitGroups: string[]) {
    const focus = boundaryRows(boundaries).flatMap(({ indices, groups }) =>
      groups.some((name) => hitGroups.includes(name)) ? indices : []);
    toggleGroup(group);
    if (group !== selected || focus.some((index) => !boundaryFocus.includes(index))) setBoundaryFocus(focus);
  }
  function highlightBoundary(indices: number[], toggle = false) {
    setBoundaryFocus((current) => toggle && current.length === indices.length && indices.every((index) => current.includes(index))
      ? [] : indices);
  }
  function applySettings(config: Settings) {
    const nextLanguage = config.language === 'en' ? 'en' : 'ru';
    rememberLanguage(nextLanguage);
    setLanguage(nextLanguage);
    setSettings({ ...config, language: nextLanguage });
  }
  useEffect(() => {
    document.documentElement.lang = storedLanguage();
    void api<Settings>('settings').then(async (config) => {
      applySettings(config);
      if (config.last_project) activate(await api<Project>('open_project', { project: config.last_project }));
    }).catch((error: unknown) => show(String(error), true)).finally(() => setLaunching(false));
  }, []);
  useEffect(() => setBoundaryFocus([]), [mesh, boundaryJson]);
  useEffect(() => {
    setPreview(null);
    if (!path || !mesh) return;
    const partitions = project?.summary?.surface_partitions ?? {};
    select((current) => Object.hasOwn(partitions, current) ? '' : current);
    const names = new Set(project?.summary?.groups.map(({ name }) => name));
    setBoundaryTargets((current) => current?.some((name) => !names.has(name))
      ? current.filter((name) => names.has(name)) : current);
    let cancelled = false;
    void api<Preview>('mesh_preview', { project: path }).then((data) => {
      if (!cancelled) setPreview(data);
    }).catch((error: unknown) => { if (!cancelled) show(String(error), true); });
    return () => { cancelled = true; };
  }, [path, mesh, materials]);
  useEffect(() => {
    if (!path) return;
    let cancelled = false;
    let reading = false;
    const timer = window.setInterval(async () => {
      if (reading || document.hidden || savingFocus.current) return;
      const version = snapshotVersion.current;
      try {
        reading = true;
        const next = await api<Project>('project', { project: path });
        if (!cancelled) setProject((current) =>
          version === snapshotVersion.current && current?.path === path && current.revision <= next.revision ? next : current);
      } catch (error) { if (!cancelled) show(String(error), true); }
      finally { reading = false; }
    }, 1700);
    return () => { cancelled = true; window.clearInterval(timer); };
  }, [path]);
  useEffect(() => {
    if (!message || message.error) return;
    const timeout = window.setTimeout(() => setMessage(undefined), 4500);
    return () => window.clearTimeout(timeout);
  }, [message]);

  async function handle(action: string, args: Record<string, unknown>, feedback?: string): Promise<boolean> {
    setPending(action);
    setMessage(undefined);
    try {
      if (['open_project', 'new_project'].includes(action)) {
        activate(await api<Project>(action, args));
      } else if (action === 'save_settings') {
        const next = await api<Settings>(action, args);
        if ('zai_key' in args && !next.zai_key_source) throw new Error(t('restartSettingsService'));
        if (typeof args.zai_key === 'string' && next.zai_key_source !== 'saved') throw new Error(t('keySaveFailed'));
        if (next.solver !== settings?.solver || next.fem_root !== settings?.fem_root) setTimeEstimate(undefined);
        applySettings(next);
      } else if (action === 'validate') {
        const reply = await api<{ valid: boolean; issues: string[]; warnings?: string[] }>(action, { project: path, ...args });
        const messages = reply.valid ? [t('caseValid'), ...(reply.warnings ?? [])] : reply.issues;
        show(messages.map(message => stabilityMessage(message, t)).join('\n'), !reply.valid);
      } else if (action === 'estimate_run') {
        if (!project) return false;
        const estimate = await api<RunTimeEstimate>(action, { project: project.path });
        setTimeEstimate({ path: project.path, revision: project.revision, seconds: estimate.estimated_seconds });
      } else if (action === 'preview_result') {
        const preview = await api<{ displayed_step: number; first_bad_step: number | null }>(action, { project: path, ...args });
        if (preview.first_bad_step != null) {
          show([
            `${t('previewInvalidGeometry')} ${number.format(preview.first_bad_step)}.`,
            `${t('previewDisplayedStep')} ${number.format(preview.displayed_step)}.`,
          ].join(' '), true);
          return true;
        }
      } else {
        const configurationAction = ['save_grain_configuration', 'generate_grain_configurations',
          'select_grain_configuration', 'remove_grain_configuration', 'start_grain_batch'].includes(action);
        const distribution = action === 'generate_grain_configurations' ? args.distribution as GrainSizeDistribution | undefined : undefined;
        const exactAdvancedCount = distribution?.mode === 'mean_size' && distribution.grain_count != null;
        const simplexMesh = !!(project?.summary?.types['Tetrahedron 4'] || project?.summary?.types['Triangle 3']);
        const periodicEdit = action === 'apply_boundary_conditions' && Array.isArray(args.conditions)
          && args.conditions.some((condition) => condition?.kind === 'periodic');
        const protocol = action === 'send_chat' || periodicEdit || simplexMesh && ['start_run', 'save_case', 'apply_boundary_conditions'].includes(action)
          ? AGENT_PROTOCOL : exactAdvancedCount ? 25 : distribution ? 24 : configurationAction ? 23
          : ['send_chat', 'reset_chat', 'start_run', 'split_surface', 'apply_boundary_conditions',
            'remove_duplicate_surface_group', 'repartition_mesh_grains'].includes(action) ? 22 : 0;
        if ((settings?.agent_protocol ?? 0) < protocol) {
          const current = await api<Settings>('settings');
          if ((current.agent_protocol ?? 0) < protocol) throw new Error(t('restartToolsService'));
          applySettings(current);
        }
        if (action === 'start_run') {
          if (!project) return false;
          await startProjectRun(project.path, project.revision);
        } else if (action === 'start_grain_batch') {
          if (!project) return false;
          await startProjectBatch(project.path, project.revision, args.configuration_ids as string[]);
        } else {
          await api(action, { project: path, ...args });
        }
        if (action === 'reset_chat') snapshotVersion.current += 1;
        if (path && action !== 'open_result') {
          const version = snapshotVersion.current;
          const next = await api<Project>('project', { project: path });
          setProject((current) => version === snapshotVersion.current && current?.path === path &&
            current.revision <= next.revision ? next : current);
        }
        if (action === 'start_run' || action === 'start_grain_batch') setView('runs');
        if (['undo_case', 'import_case', 'cube', 'import_mesh', 'import_cad_mesh'].includes(action)) {
          select(''); setBoundaryTargets(undefined); setView('mesh');
        }
        if (action === 'refine_cad_mesh' || action === 'subdivide_mesh') setView('mesh');
      }
      if (feedback) show(feedback);
      return true;
    } catch (error) { show(String(error), true); return false; }
    finally { setPending(''); }
  }
  const perform: Action = (action, args = {}, feedback) => handle(action,
    action === 'send_chat' ? { ...args, group: selected } : args, feedback);

  function focusGrain(group: string | null) {
    if (!project?.mesh) return;
    const { path, revision, mesh } = project;
    snapshotVersion.current++;
    savingFocus.current++;
    setProject(current => current?.path === path && current.mesh === mesh ? { ...current, preview_grain: group } : current);
    focusWrites.current = focusWrites.current.then(async () => {
      try { await api('select_preview_grain', { project: path, revision, group }); }
      catch (error) { show(String(error), true); }
      finally { savingFocus.current--; }
    });
  }

  async function stopRun() {
    if (!path || !activeRun || stoppingRun) return;
    setStoppingRun(true);
    setMessage(undefined);
    try {
      const stopped = await api<Run>('stop_run', { project: path, run_id: activeRun.run_id });
      snapshotVersion.current += 1;
      setProject((current) => current?.path === path ? { ...current, runs: current.runs.map((run) =>
        run.run_id === stopped.run_id ? { ...run, ...stopped } : run) } : current);
      if (stopped.state === 'cancelled') show(t('runStopped'));
    } catch (error) { show(String(error), true); }
    finally { setStoppingRun(false); }
  }

  function showGroupMenu(groups: string[], x: number, y: number) {
    if (!project || pending || dialog || renameTarget || partitionTarget || !groups.length) return;
    select(groups.includes(selected) ? selected : groups[0]);
    setGroupMenu({ groups, x, y, revision: project.revision, project: project.path });
  }

  function openFacePartition(group: string, context?: GroupMenuPosition) {
    if (!project || project.summary?.dimension !== 3 || pending) return;
    setPartitionTarget({ group, project: context?.project ?? project.path, revision: context?.revision ?? project.revision });
    setGroupMenu(undefined);
    setMessage(undefined);
    select(group);
  }

  async function pick(action: 'open_project' | 'import_case' | 'import_mesh') {
    const path = await choosePath(action === 'open_project' ? 'directory' : action === 'import_case' ? 'case' : 'mesh');
    if (path) await perform(action, action === 'open_project' ? { project: path } : { path });
  }

  return <LanguageContext.Provider value={language}><div className="app-shell">
    <header className="topbar">
      <div className="brand"><div className="brand-mark"><Box size={24} strokeWidth={1.55}/></div><div><h1>FEM Workbench</h1>{project && <span className="project-caption" title={project.path}>{projectName}</span>}</div></div>
      {!browseProjects && project && <div className="top-project">
        <button type="button" className="button" aria-label={t('openProject')} title={t('openProject')} disabled={!!pending}
          onClick={() => setProjectsOpen(true)}><FolderOpen size={16} aria-hidden="true"/> <span>{t('openProject')}</span></button>
        <button className="icon-btn" disabled={!!pending} title={t('newProject')} aria-label={t('newProject')} onClick={() => setDialog('new')}><Plus size={19}/></button>
        <button type="button" className="icon-btn" aria-label={t('undoCase')} title={t('undoCase')}
          disabled={!!pending || project.undo_revision == null}
          onClick={() => void perform('undo_case', { revision: project.revision }, t('caseUndone'))}><Undo2 size={17}/></button>
      </div>}
      <div className="top-actions">{project && !browseProjects && <><div className="solver-pill"><span className="status-dot succeeded"/> FEM</div>
        <button className="button secondary" aria-label={t('checkCase')} title={t('checkCaseHint')}
          disabled={!project.case || !!pending} onClick={() => void perform('validate')}><ScanLine size={16}/> <span>{t('checkCase')}</span></button>
        <button className="button" type="button" disabled={!project.case || !!pending || !!activeRun || batchBusy || stoppingRun}
          aria-busy={estimating || undefined} title={estimatedTime ? t('refreshRunTime') : undefined}
          aria-label={estimatedTime ? `${t('refreshRunTime')} · ${estimatedTime}` : undefined}
          onClick={() => void perform('estimate_run')}>
          {estimatedTime ? <>{estimatedTime}
            <RefreshCw size={15} className={estimating ? 'spin' : undefined} aria-hidden="true"/></> : <>
            {estimating ? <LoaderCircle size={15} className="spin" aria-hidden="true"/> : <Timer size={15} aria-hidden="true"/>}
            {t(estimating ? 'estimatingRunTime' : 'estimateRunTime')}
          </>}
        </button>
        {activeRun || stoppingRun ? <button className="button danger" type="button" disabled={stoppingRun}
          onClick={() => void stopRun()}>
          {stoppingRun ? <LoaderCircle size={15} className="spin" aria-hidden="true"/> : <Square size={13} fill="currentColor" aria-hidden="true"/>}
          {t(stoppingRun ? 'stoppingRun' : 'stopRun')}
        </button> : <button className="button primary" disabled={!project.case || !!pending || batchBusy}
          onClick={() => void perform('start_run', {}, t('runStarted'))}><Play size={15} fill="currentColor"/> {t('run')}</button>}</>}
      {project && !browseProjects && <button className="icon-btn chat-toggle" ref={chatToggle} aria-expanded={chatOpen}
        aria-controls="project-chat" aria-label={chatOpen ? t('collapseChat') : t('showChat')}
        title={chatOpen ? t('collapseChat') : t('showChat')} onClick={() => setChatOpen((open) => !open)}>
        <MessageSquare size={18}/>{!chatOpen && project.chat.active && <span className="status-dot running"/>}
      </button>}
      <button className="icon-btn settings-button" aria-label={t('settings')} title={t('settings')} disabled={launching || !settings} onClick={() => setDialog('settings')}><Settings2 size={20}/></button></div>
    </header>

    {launching ? <main className="empty-panel">
      <LoaderCircle className="spin" size={28} aria-hidden="true"/>
      <p role="status">{t(settings?.last_project ? 'openingLastProject' : 'startingService')}</p>
    </main> : <div className={`work-area${browseProjects ? ' browse-projects' : chatOpen ? '' : ' chat-collapsed'}`}>
      <aside className="nav" aria-label={t('projectSections')}>
        {project && <section className="nav-folder"><h2>{t('project')}</h2><strong title={project.path}>{projectName}</strong></section>}
        <nav className="nav-links">
          <button className="nav-item" title={t('projects')} aria-label={t('projects')}
            aria-current={browseProjects ? 'page' : undefined} onClick={() => setProjectsOpen(true)}><Folders size={18}/><span className="nav-label">{t('projects')}</span></button>
          {project && <>
            <button className="nav-item" title={t('meshAndBoundary')} aria-label={t('meshAndBoundary')} aria-current={!browseProjects && view === 'mesh' ? 'page' : undefined}
              onClick={() => navigate('mesh')}><Layers3 size={18}/><span className="nav-label">{t('meshAndBoundary')}</span></button>
            <button className="nav-item" title={t('inputJson')} aria-label={t('inputJson')} aria-current={!browseProjects && view === 'json' ? 'page' : undefined}
              onClick={() => navigate('json')}><Braces size={18}/><span className="nav-label">{t('inputJson')}</span></button>
            <button className="nav-item" title={t('runs')} aria-label={t('runs')} aria-current={!browseProjects && view === 'runs' ? 'page' : undefined}
              onClick={() => navigate('runs')}><Activity size={18}/><span className="nav-label">{t('runs')}</span>{project.runs.length > 0 && <span className="count">{project.runs.length}</span>}</button>
          </>}
        </nav>
        {!browseProjects && project?.summary && <section className="mesh-meta"><h3>{t('activeMesh')}</h3><span title={mesh ?? undefined}>{mesh?.split('/').at(-1)}</span>
          {cadSource && <p className="mesh-source"><span>{t('cadSource')}</span><span title={cadSource}>{cadSource}</span></p>}
          <dl><div><dt>{t('nodes')}</dt><dd>{number.format(project.summary.nodes)}</dd></div><div><dt>{t('elements')}</dt><dd>{number.format(project.summary.elements)}</dd></div></dl>
          <div className="element-types">{Object.entries(project.summary.types).map(([name, count]) => <span key={name}>{
            ({ 'Hexahedron 8': 'Hex8', 'Tetrahedron 4': 'Tet4', 'Triangle 3': 'Tri3', 'Quadrilateral 4': 'Quad4' } as Record<string, string>)[name] ?? name
          }{Object.keys(project.summary!.types).length > 1 ? ` · ${count}` : ''}</span>)}</div>
        </section>}
      </aside>

      {browseProjects && <ProjectsPanel active={path} disabled={!!pending}
        open={(projectPath) => projectPath === path ? setProjectsOpen(false) : void perform('open_project', { project: projectPath })}
        browse={() => void pick('open_project')} create={() => setDialog('new')}/>}
      {project && <>
      <aside className="chat-column" id="project-chat" aria-labelledby="chat-heading" hidden={!chatOpen || browseProjects}>
        <header className="panel-heading">
          <MessageSquare size={16}/><h2 id="chat-heading">{t('chat')}</h2>
          <button className="icon-btn subtle collapse-chat" title={t('collapseChat')} aria-label={t('collapseChat')} onClick={() => {
            setChatOpen(false);
            chatToggle.current?.focus();
          }}><PanelLeftClose size={17}/></button>
        </header>
        <Chat key={project.path} project={project} settings={settings} busy={!!pending} perform={perform}
          extensions={() => setDialog('extensions')}/>
      </aside>

      <main className="workspace" hidden={browseProjects}>
        {view === 'mesh' && <><header className="pane-head mesh-toolbar"><div><Layers3 size={18}/><h2>{t('meshAndBoundary')}</h2></div><div className="head-actions">
          <button className="button" disabled={!!pending} onClick={() => void pick('import_case')}><FileInput size={16}/> {t('importJson')}</button>
          <button className="button" disabled={!!pending} onClick={() => void pick('import_mesh')}><FolderOpen size={16}/> {t('importMesh')}</button>
          <button className="button" disabled={!!pending} onClick={() => setDialog('cad')}><FileBox size={16}/> {t('importCad')}</button>
          {project.cad_meshing && <button className="button" disabled={!!pending} onClick={() => setDialog('refinement')}><ScanLine size={16}/> {t('refineMesh')}</button>}
          {canSubdivide && <button className="button" disabled={!!pending} title={`${t('elements')} · ${number.format(hex8Count * 8)}`}
            onClick={() => void perform('subdivide_mesh', { revision: project.revision }, t('meshSubdivided'))}>
            <Layers3 size={16}/> {t('subdivideMesh')}
          </button>}
          {project.summary?.dimension === 3 && <button className="button" disabled={!!pending}
            onClick={() => { setMessage(undefined); setDialog('periodic-rve'); }}><Box size={16}/> {t('periodicRve')}</button>}
          {canRepartition && <button className="button" disabled={!!pending} onClick={() => {
            setMessage(undefined);
            setDialog('grains');
          }}><SplitSquareHorizontal size={16}/> {t('repartitionGrains')}</button>}
          {canSubdivide && <button className="button" disabled={!!pending}
            aria-label={t('grainConfigurations')} title={activeConfiguration?.name}
            onClick={() => { setMessage(undefined); setDialog('grain-configurations'); }}>
            <Folders size={16}/> {t('grainConfigurations')}
            {activeConfiguration && <span className="configuration-current">{activeConfiguration.name}</span>}
          </button>}
          <button className="button tint" disabled={!!pending} onClick={() => setDialog('cube')}><Plus size={16}/> {t('gmshCube')}</button>
        </div></header><MeshView key={project.path} data={preview} project={project.path} mesh={project.mesh}
          focusedGrain={project.preview_grain ?? null} onFocusGrain={focusGrain}
          configurationId={activeConfiguration?.id} boundaries={boundaries} focusedBoundaries={focusedBoundaries}
          showBoundary={showBoundary} highlightedGroups={highlightedGroups}
          onSelect={selectMeshGroup} onGroupMenu={showGroupMenu}/></>}
        {view === 'json' && <JsonEditor key={project.path} project={project} settingsHost={caseSettingsHost}
          perform={perform} disabled={!!pending}/>}
        {view === 'runs' && <Runs key={project.path} project={project} perform={perform} disabled={!!pending}/>}
      </main>

      <aside className="right-pane" aria-labelledby="properties-heading" hidden={browseProjects}>
        <header className="panel-heading"><Settings2 size={16}/><h2 id="properties-heading">{t(view === 'json' ? 'femSettings' : 'properties')}</h2></header>
        {view === 'json' && <div className="inspector settings-inspector" ref={setCaseSettingsHost}/>}
        <div className="case-properties-host" hidden={view === 'json'}><Properties key={project.path} project={project} selected={selected} select={select} toggleGroup={toggleGroup} perform={perform}
          boundaryTargets={boundaryTargets} setBoundaryTargets={(groups) => {
            setBoundaryTargets(groups);
            if (groups) setBoundaryFocus([]);
          }}
          boundaryFocus={boundaryFocus} highlightBoundary={highlightBoundary}
          disabled={!!pending} onGroupMenu={showGroupMenu} onPartition={openFacePartition} curveChange={curveChange}
          showBoundary={showBoundary} toggleBoundary={(visible) => {
            setShowBoundary(visible);
            setBoundaryFocus([]);
            if (visible && view !== 'mesh') navigate('mesh');
          }}
          openCurve={(name) => {
            const curve = name ? project.case?.boundary_conditions?.amplitudes?.[name] : undefined;
            setEditedCurve(name && curve ? { name, curve } : undefined);
            setMessage(undefined);
            setDialog('amplitude');
          }}
          openInclusion={() => { setMessage(undefined); setDialog('inclusion'); }}/></div>
      </aside>
      </>}
    </div>}
    <footer className="statusbar"><span>{!launching && (pending ? <><LoaderCircle size={14} className="spin"/> {t('performingAction')}</> : <><span className={`status-dot ${latest?.state ?? ''}`}/>{latest ? `${t('latestRun')} · ${t(latest.state)}` : t('projectService')}</>)}</span><span>{project?.path ?? 'FEM Workbench'}</span></footer>
    {message && !((dialog || renameTarget) && message.error) && <div className={`toast ${message.error ? 'error' : ''}`} role={message.error ? 'alert' : 'status'}>{message.error ? <CircleAlert size={18}/> : <Check size={18}/>}<span>{message.text}</span><button aria-label={t('dismissNotice')} className="icon-btn" onClick={() => setMessage(undefined)}><X size={15}/></button></div>}

    {groupMenu && <FaceGroupMenu position={groupMenu} close={() => setGroupMenu(undefined)}
      onPartition={project?.summary?.dimension === 3 ? (group) => openFacePartition(group, groupMenu) : undefined}
      removableGroups={project?.summary?.removable_surface_groups}
      onRemoveDuplicate={async (group) => {
        setGroupMenu(undefined);
        if (await perform('remove_duplicate_surface_group', { group, revision: groupMenu.revision }, t('duplicateFaceGroupRemoved'))) {
          select('');
          setBoundaryTargets(undefined);
        }
      }}
      onRename={(group) => {
      setRenameTarget({ group, project: groupMenu.project, revision: groupMenu.revision });
      setGroupMenu(undefined);
      setMessage(undefined);
      select(group);
    }}/>}
    {renameTarget && project?.path === renameTarget.project && <Modal title={t('renameFace')} close={() => {
      setRenameTarget(undefined);
      setMessage(undefined);
    }} error={message?.error ? message.text : undefined}><RenameFace group={renameTarget.group} busy={pending === 'rename_surface_group'} onRename={async (name) => {
      if (await perform('rename_surface_group', { group: renameTarget.group, name, revision: renameTarget.revision }, t('faceRenamed'))) {
        select(name);
        setRenameTarget(undefined);
      }
    }}/></Modal>}
    {partitionTarget && project?.path === partitionTarget.project && <Modal title={t('partitionFace')} close={() => {
      setPartitionTarget(undefined);
      setMessage(undefined);
    }} error={message?.error ? message.text : undefined}>
      <FacePartition group={partitionTarget.group} project={partitionTarget.project} revision={partitionTarget.revision}
        mesh={preview} disabled={!!pending} onApply={async (partition) => {
          if (await perform('split_surface', { partition, revision: partitionTarget.revision }, t('facePartitioned'))) {
            setPartitionTarget(undefined);
          }
        }}/>
    </Modal>}
    {dialog === 'new' && <Modal title={t('newProject')} close={() => { setDialog(null); setMessage(undefined); }} error={message?.error ? message.text : undefined}><NewProject busy={pending === 'new_project'} onCreate={async (name, directory) => {
      if (await perform('new_project', { name, directory })) setDialog(null);
    }}/></Modal>}
    {dialog === 'cube' && <Modal title={t('gmshCubeDialog')} close={() => { setDialog(null); setMessage(undefined); }} error={message?.error ? message.text : undefined}><Cube onGenerate={async (size, divisions) => {
      if (await perform('cube', { size, divisions }, t('generatedMesh'))) setDialog(null);
    }}/></Modal>}
    {dialog === 'periodic-rve' && project && <Modal title={t('periodicRve')} close={() => {
      setDialog(null); setMessage(undefined);
    }} error={message?.error ? message.text : undefined}>
      <PeriodicRve project={project} perform={perform} disabled={!!pending}/>
    </Modal>}
    {dialog === 'grain-configurations' && project && <Modal title={t('grainConfigurations')} close={() => {
      setDialog(null);
      setMessage(undefined);
    }} error={message?.error ? message.text : undefined}>
      <GrainConfigurations key={project.path} project={project} maxGrains={Math.min(32, hex8Count)}
        disabled={!!pending} canGenerate={canRepartition} solving={!!activeRun || batchBusy} perform={perform}
        onClose={() => setDialog(null)}/>
    </Modal>}
    {dialog === 'grains' && project && <Modal title={t('repartitionGrains')} close={() => {
      setDialog(null);
      setMessage(undefined);
    }} error={message?.error ? message.text : undefined}>
      <form className="form-stack" onSubmit={async (event) => {
        event.preventDefault();
        const fields = new FormData(event.currentTarget);
        const parameters = { count: Number(fields.get('count')), seed: Number(fields.get('seed')) };
        if (await perform('repartition_mesh_grains', { revision: project.revision, parameters }, t('grainsRepartitioned'))) {
          setDialog(null);
        }
      }}>
        <p className="muted">{t('grainPartitionHint')}</p>
        <label className="parameter-field">{t('grainPartitionCount')}
          <input data-initial-focus name="count" type="number" min={1} max={Math.min(32, hex8Count)} step={1}
            defaultValue={Math.min(3, hex8Count)} required disabled={!!pending}/>
        </label>
        <label className="parameter-field">{t('grainPartitionSeed')}
          <input name="seed" type="number" min={Number.MIN_SAFE_INTEGER} max={Number.MAX_SAFE_INTEGER} step={1}
            defaultValue={17} required disabled={!!pending}/>
        </label>
        <footer className="form-footer"><button className="button primary" disabled={!!pending}><Check size={16}/> {t('apply')}</button></footer>
      </form>
    </Modal>}
    {dialog === 'cad' && <Modal title={t('importCad')} close={() => { setDialog(null); setMessage(undefined); }} error={message?.error ? message.text : undefined}>
      <CadImport busy={pending === 'import_cad_mesh'} onError={(error) => show(String(error), true)} onImport={async (path, mesh_size) => {
        if (await perform('import_cad_mesh', { path, mesh_size }, t('cadImported'))) setDialog(null);
      }}/>
    </Modal>}
    {dialog === 'refinement' && project?.cad_meshing && <Modal title={t('refineMeshTitle')} close={() => { setDialog(null); setMessage(undefined); }} error={message?.error ? message.text : undefined}>
      <MeshRefinement options={project.cad_meshing} groups={project.summary?.groups.filter((group) => group.dimension === 2).map((group) => group.name) ?? []}
        selected={selected} revision={project.revision} busy={pending === 'refine_cad_mesh'} onApply={async (refinements, revision, mesh_size) => {
          if (await perform('refine_cad_mesh', { refinements, revision, mesh_size }, t('meshRefined'))) setDialog(null);
        }}/>
    </Modal>}
    {dialog === 'amplitude' && project?.case && <Modal title={t(editedCurve ? 'editCurve' : 'newCurve')}
      close={() => { setDialog(null); setMessage(undefined); }}
      error={message?.error ? message.text : undefined}>
      <AmplitudeEditor curves={project.case.boundary_conditions?.amplitudes ?? {}} duration={project.case.time?.t_end}
        initial={editedCurve} busy={pending === 'apply_boundary_conditions' || pending === 'save_case'} onSave={async (name, curve) => {
          if (editedCurve && project.case) {
            const boundary = project.case.boundary_conditions;
            const amplitudes = boundary.amplitudes;
            const previousName = editedCurve.name;
            if (!amplitudes || !Object.hasOwn(amplitudes, previousName)
              || JSON.stringify(amplitudes[previousName]) !== JSON.stringify(editedCurve.curve)) {
              show(t('curveChangedElsewhere'), true);
              return;
            }
            const change = { name, previousName };
            const next = { ...project.case, boundary_conditions: { ...boundary,
              amplitudes: updateCurve(amplitudes, change, curve),
              boundary: boundary.boundary.map((condition) => updateCurveReference(condition, change)),
            } };
            if (await perform('save_case', { case: next, revision: project.revision }, t('curveUpdated'))) {
              if (name !== previousName) setCurveChange(change);
              setDialog(null);
            }
            return;
          }
          if (await perform('apply_boundary_conditions', { conditions: [], amplitudes: { [name]: curve }, revision: project.revision })) {
            setCurveChange({ name });
            setDialog(null);
          }
        }}/>
    </Modal>}
    {dialog === 'inclusion' && project?.case && <Modal title={t('addInclusion')}
      close={() => { setDialog(null); setMessage(undefined); }} error={message?.error ? message.text : undefined}>
      <InclusionEditor bounds={project.summary?.bounds} revision={project.revision} busy={pending === 'create_crystal_inclusion'}
        onInput={() => { if (message?.error) setMessage(undefined); }}
        onCreate={async (shape, material, revision) => {
          if (await perform('create_crystal_inclusion', { shape, material, revision }, t('inclusionCreated'))) setDialog(null);
        }}/>
    </Modal>}
    {dialog === 'settings' && settings && <Modal title={t('settings')} close={() => { setDialog(null); setMessage(undefined); }} error={message?.error ? message.text : undefined}><SettingsPanel value={settings} busy={pending === 'save_settings'} onSave={async (nextSettings, key) => {
      const options = key === undefined ? {} : { zai_key: key };
      if (await perform('save_settings', { settings: nextSettings, ...options }, translate(nextSettings.language, 'settingsSaved'))) setDialog(null);
    }}/></Modal>}
    {dialog === 'extensions' && project && <Modal title={t('projectExtensions')} close={() => { setDialog(null); setMessage(undefined); }} error={message?.error ? message.text : undefined}><ExtensionsPanel project={project} perform={perform} disabled={!!pending}/></Modal>}
  </div></LanguageContext.Provider>;
}

function FaceGroupMenu({ position, close, onRename, onPartition, removableGroups, onRemoveDuplicate }: {
  position: GroupMenuPosition; close: () => void; onRename: (group: string) => void; onPartition?: (group: string) => void;
  removableGroups?: Record<string, string[]>; onRemoveDuplicate: (group: string) => void;
}) {
  const { t } = useLanguage();
  const menu = useRef<HTMLDivElement>(null);
  useEffect(() => {
    const element = menu.current;
    if (!element) return;
    element.style.left = `${Math.max(4, Math.min(position.x, window.innerWidth - element.offsetWidth - 4))}px`;
    element.style.top = `${Math.max(4, Math.min(position.y, window.innerHeight - element.offsetHeight - 4))}px`;
    element.querySelector('button')?.focus();
  }, [position]);

  return <div className="face-menu-layer" onPointerDown={(event) => {
    if (event.target === event.currentTarget) close();
  }} onContextMenu={(event) => { event.preventDefault(); close(); }}>
    <div className="face-menu" ref={menu} role="menu" aria-label={t('faceGroups')} style={{ left: position.x, top: position.y }}
      onKeyDown={(event) => {
        if (event.key === 'Escape') { event.preventDefault(); close(); }
        if (event.key !== 'ArrowUp' && event.key !== 'ArrowDown') return;
        const items = Array.from(event.currentTarget.querySelectorAll('button'));
        const current = items.indexOf(document.activeElement as HTMLButtonElement);
        const next = event.key === 'ArrowDown' ? current + 1 : current - 1;
        event.preventDefault();
        items[(next + items.length) % items.length]?.focus();
      }}>
      {position.groups.map((group) => <div key={group} role="presentation">
        <button type="button" className="face-menu-item" role="menuitem" onClick={() => onRename(group)}>
          <Pencil size={15}/><span>{t('renameFace')}</span><small>{group}</small>
        </button>
        {onPartition && <button type="button" className="face-menu-item" role="menuitem" onClick={() => onPartition(group)}>
          <SplitSquareHorizontal size={15}/><span>{t('partitionFace')}</span><small>{group}</small>
        </button>}
        {removableGroups && Object.hasOwn(removableGroups, group) &&
          <button type="button" className="face-menu-item" role="menuitem" onClick={() => onRemoveDuplicate(group)}>
            <Trash2 size={15}/><span>{t('removeDuplicateFaceGroup')}</span><small>{group}</small>
          </button>}
      </div>)}
    </div>
  </div>;
}

function RenameFace({ group, busy, onRename }: { group: string; busy: boolean; onRename: (name: string) => Promise<void> }) {
  const { t } = useLanguage();
  const [name, setName] = useState(group);
  const valid = !!name.trim() && name.trim() !== group;
  return <form className="form-stack" onSubmit={(event) => {
    event.preventDefault();
    if (valid && !busy) void onRename(name.trim());
  }}>
    <ParameterField label={t('faceName')} topic="faceName"><input data-initial-focus value={name} onFocus={(event) => event.currentTarget.select()}
      onChange={(event) => setName(event.target.value)} maxLength={96} required disabled={busy}/></ParameterField>
    <footer className="form-footer"><button className="button primary" disabled={!valid || busy}><Check size={16}/> {t('save')}</button></footer>
  </form>;
}

function NewProject({ busy, onCreate }: { busy: boolean; onCreate: (name: string, directory?: string) => Promise<void> }) {
  const { t } = useLanguage();
  const [name, setName] = useState('');
  const [directory, setDirectory] = useState('');
  const [choosing, setChoosing] = useState(false);
  const directoryId = useId();
  const projectName = name.trim();
  async function browse() {
    setChoosing(true);
    try {
      const path = await choosePath('directory');
      if (path) setDirectory(path);
    } finally { setChoosing(false); }
  }
  return <form className="form-stack" onSubmit={(event) => {
    event.preventDefault();
    if (!busy && !choosing && projectName) void onCreate(projectName, directory || undefined);
  }}>
    <label>{t('projectName')}<input data-initial-focus value={name} onChange={(event) => setName(event.target.value)}
      required disabled={busy}/></label>
    <div className="project-directory">
      <label htmlFor={directoryId}>{t('parentFolder')}</label>
      <div className="field-with-button">
        <input id={directoryId} value={directory} readOnly placeholder={t('defaultProjectLocation')} title={directory || undefined}/>
        <button type="button" className="button" disabled={busy || choosing} onClick={() => void browse()}><FolderOpen size={16}/> {t('choose')}</button>
        {directory && <button type="button" className="icon-btn" disabled={busy || choosing} onClick={() => setDirectory('')}
          aria-label={t('clearProjectLocation')} title={t('clearProjectLocation')}><X size={16} aria-hidden="true"/></button>}
      </div>
    </div>
    <footer className="form-footer"><button className="button primary" disabled={busy || choosing || !projectName}><Plus size={15}/> {t('createProject')}</button></footer>
  </form>;
}

function Cube({ onGenerate }: { onGenerate: (size: number, divisions: number) => Promise<void> }) {
  const { t, number } = useLanguage();
  const [size, setSize] = useState('1');
  const [count, setCount] = useState('10');
  const [busy, setBusy] = useState(false);
  return <form className="form-stack" onSubmit={async (event) => {
    event.preventDefault(); setBusy(true);
    try { await onGenerate(Number(size), Number(count)); } finally { setBusy(false); }
  }}>
    <ParameterField label={t('sideLength')} topic="cubeSize"><input inputMode="decimal" type="number" step="any" min="0.000002"
      required autoFocus value={size} onChange={(event) => setSize(event.target.value)}/></ParameterField>
    <ParameterField label={t('elementsPerAxis')} topic="cubeDivisions"><input type="number" min="1" max="28"
      required value={count} onChange={(event) => setCount(event.target.value)}/></ParameterField>
    <p className="muted">{number.format(Number(count) ** 3)} {t('cubeMeshSummary')}</p>
    <footer className="form-footer"><button className="button primary" disabled={busy}><Box size={17}/> {busy ? t('generating') : t('generateMesh')}</button></footer>
  </form>;
}

function CadImport({ busy, onError, onImport }: {
  busy: boolean; onError: (error: unknown) => void; onImport: (path: string, size: number | null) => Promise<void>;
}) {
  const { t } = useLanguage();
  const [path, setPath] = useState('');
  const [size, setSize] = useState('');
  async function choose() {
    try {
      const selectedPath = await choosePath('cad');
      if (selectedPath) setPath(selectedPath);
    } catch (error) {
      onError(error);
    }
  }
  return <form className="form-stack" onSubmit={(event) => {
    event.preventDefault();
    if (path && !busy) void onImport(path, size ? Number(size) : null);
  }}>
    <ParameterLabel htmlFor="cad-file" label={t('cadFile')} topic="cadFile"/>
    <div className="field-with-button">
      <input id="cad-file" value={path} title={path} placeholder={t('chooseCadFile')} readOnly/>
      <button type="button" className="button" disabled={busy} autoFocus onClick={() => void choose()}><FolderOpen size={16}/> {t('choose')}</button>
    </div>
    <p className="muted">{t('cadImportHint')}</p>
    <ParameterField label={t('cadMeshSize')} topic="cadMeshSize"><input type="number" inputMode="decimal" step="any" min="0"
      placeholder={t('automatic')} value={size} disabled={busy} onChange={(event) => setSize(event.target.value)}/></ParameterField>
    <footer className="form-footer"><button className="button primary" disabled={!path || (!!size && !(Number(size) > 0)) || busy}>
      <FileBox size={16}/> {busy ? t('generating') : t('generateMesh')}
    </button></footer>
  </form>;
}

function MeshRefinement({ options, groups, selected, revision, busy, onApply }: {
  options: NonNullable<Project['cad_meshing']>; groups: string[]; selected: string; revision: number; busy: boolean;
  onApply: (refinements: CadRefinement[], revision: number, meshSize: number) => Promise<void>;
}) {
  const { t, number } = useLanguage();
  const [baseRevision] = useState(revision);
  const [originalRules] = useState(options.refinements);
  const [originalGlobal] = useState(options.mesh_size);
  const [globalSize, setGlobalSize] = useState(String(originalGlobal));
  const [rules, setRules] = useState(originalRules);
  const [scope, setScope] = useState(groups.includes(selected) ? selected : '');
  const [size, setSize] = useState(String(Number((options.mesh_size * 0.65).toPrecision(4))));
  const [distance, setDistance] = useState(String(Number((options.mesh_size * 0.4).toPrecision(4))));
  const targetSize = Number(globalSize);
  const validGlobal = Number.isFinite(targetSize) && targetSize > 0;
  const valid = validGlobal && Number(size) > 0 && Number(size) < targetSize && Number(distance) > 0 && Number.isFinite(Number(distance));
  const changed = rules !== originalRules || targetSize !== originalGlobal;

  function addRule() {
    const groupNames = scope ? [scope] : [];
    const rule = { groups: groupNames, size: Number(size), distance: Number(distance) };
    const index = rules.findIndex((entry) => entry.groups.length === groupNames.length && entry.groups[0] === groupNames[0]);
    setRules(index < 0 ? [...rules, rule] : rules.map((entry, i) => i === index ? rule : entry));
  }

  return <form className="form-stack" onSubmit={(event) => {
    event.preventDefault();
    if (!busy && validGlobal && changed) void onApply(rules, baseRevision, targetSize);
  }}>
    <ParameterField label={t('globalMeshSize')} topic="globalMeshSize"><input type="number" step="any" value={globalSize} disabled={busy}
      onChange={(event) => setGlobalSize(event.target.value)} required/></ParameterField>
    <Dropdown field label={t('face')} help="refinementSurface" value={scope} disabled={busy} onSelect={setScope}
      options={[{ value: '', label: t('allSurfaces') }, ...groups.map((group) => ({ value: group, label: group }))]}/>
    <div className="refinement-fields">
      <ParameterField label={t('localMeshSize')} topic="localMeshSize"><input type="number" step="any" value={size}
        disabled={busy} onChange={(event) => setSize(event.target.value)}/></ParameterField>
      <ParameterField label={t('transitionDistance')} topic="transitionDistance"><input type="number" step="any" value={distance}
        disabled={busy} onChange={(event) => setDistance(event.target.value)}/></ParameterField>
    </div>
    <button className="button" type="button" disabled={busy || !valid} onClick={addRule}><Plus size={16}/> {t('addRefinement')}</button>
    <div className="boundary-list">{rules.map((rule, index) => <div className="boundary-row" key={index}>
      <div><strong>{rule.groups.join(', ') || t('allSurfaces')}</strong>
        <small>{t('localMeshSize')} {number.format(rule.size)} · {t('transitionDistance')} {number.format(rule.distance)}</small>
        {validGlobal && rule.size >= targetSize && <small>{t('refinementInactive')}</small>}</div>
      <button className="icon-btn subtle" type="button" aria-label={t('removeRefinement')} title={t('removeRefinement')}
        disabled={busy} onClick={() => setRules(rules.filter((_, i) => i !== index))}><X size={15}/></button>
    </div>)}</div>
    <footer className="form-footer"><button className="button primary" disabled={busy || !validGlobal || !changed}>
      <ScanLine size={16}/> {busy ? t('generating') : t('rebuildMesh')}
    </button></footer>
  </form>;
}

createRoot(document.getElementById('root')!).render(<App/>);
