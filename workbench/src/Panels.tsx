import { useEffect, useId, useLayoutEffect, useRef, useState, type FormEvent, type ReactNode } from 'react';
import { ArrowUp, Box, Brain, Check, ChevronRight, CircleAlert, ExternalLink, FileText,
  Layers3, LoaderCircle, Plug, Plus, ScanLine, Settings2, SplitSquareHorizontal, Trash2, TrendingUp, X } from 'lucide-react';
import { readText } from '@tauri-apps/plugin-clipboard-manager';
import { api, choosePath, type Case, type Extension, type Project, type ReasoningEffort, type Run, type RunConsole, type Settings } from './api';
import { stabilityMessage, useLanguage, type Language } from './language';
import Dropdown from './Dropdown';
import BoundaryEditor from './BoundaryEditor';
import { boundaryRows } from './boundaryRows';
import type { CurveChange } from './curveEditing';
import { CalculationSettings, MaterialSettings } from './CaseSettings';
import NodalMass from './NodalMass';
import RunPlots from './RunPlots';

export type Action = (action: string, args?: Record<string, unknown>, feedback?: string) => Promise<boolean>;
export { default as Modal } from './Modal';

function InspectorSection({ title, icon, count, children, initialOpen }: {
  title: string; icon: ReactNode; count?: number; children: ReactNode; initialOpen?: boolean;
}) {
  return <details className="inspect-section inspector-settings" open={initialOpen}>
    <summary className="section-title">{icon}<h3>{title}</h3>
      {count !== undefined && <span className="count">{count}</span>}<ChevronRight size={15} aria-hidden="true"/>
    </summary>
    {children}
  </details>;
}

export function Properties({ project, selected, select, toggleGroup, perform, disabled, onGroupMenu, onPartition, curveChange, openCurve, openInclusion,
  boundaryTargets, setBoundaryTargets, boundaryFocus, highlightBoundary, showBoundary, toggleBoundary }: {
  project: Project; selected: string; select: (group: string) => void; perform: Action; disabled: boolean;
  toggleGroup: (group: string) => void;
  onGroupMenu: (groups: string[], x: number, y: number) => void;
  onPartition: (group: string) => void;
  curveChange?: CurveChange; openCurve: (name?: string) => void; openInclusion: () => void;
  boundaryTargets?: string[]; setBoundaryTargets: (groups: string[] | undefined) => void;
  boundaryFocus: readonly number[]; highlightBoundary: (indices: number[], toggle?: boolean) => void;
  showBoundary: boolean; toggleBoundary: (visible: boolean) => void;
}) {
  const { t } = useLanguage();
  const problem = project.case?.mesh.problem_type;
  const dimension = problem === 'plane_stress' || problem === 'plane_strain' || problem === 'axisymmetric' ? 2 : 3;
  const groups = project.summary?.groups.filter((group) => group.dimension === dimension - 1) ?? [];
  const regions = project.summary?.groups.filter((group) => group.dimension === dimension).map((group) => group.name) ?? [];
  const types = Object.keys(project.summary?.types ?? {});
  const canAddInclusion = types.length === 1 && types[0] === 'Hexahedron 8';
  const boundaryCount = boundaryRows(project.case?.boundary_conditions?.boundary ?? []).length;
  const canShowBoundary = !!project.mesh && boundaryCount > 0;
  return <div className="inspector">
    <InspectorSection title={t('faceGroups')} icon={<Layers3 size={16}/>} count={groups.length} initialOpen>
      {!groups.length && <p className="muted">{t('noFaceGroups')}</p>}
      <div className="group-list" aria-label={t('faceGroups')}>{groups.map((group) => <button key={group.id} title={group.name} aria-pressed={selected === group.name} className={selected === group.name ? 'choice active' : 'choice'} onClick={() => toggleGroup(group.name)}
        onContextMenu={(event) => {
          if (group.dimension !== 2) return;
          event.preventDefault();
          const anchor = event.currentTarget.getBoundingClientRect();
          onGroupMenu([group.name], event.clientX || anchor.left, event.clientY || anchor.bottom);
        }}>
        <span className="face-mark"/><span className="group-name">{group.name}</span><ChevronRight size={13}/></button>)}</div>
      {project.summary?.dimension === 3 && groups.length > 0 && <button className="button compact face-partition-button"
        type="button" disabled={disabled || !groups.some((group) => group.name === selected)} onClick={() => onPartition(selected)}>
        <SplitSquareHorizontal size={15}/> {t('partitionFace')}
      </button>}
    </InspectorSection>
    {project.case && <>
      <InspectorSection title={t('boundaryConditions')} icon={<ScanLine size={16}/>}
        count={boundaryCount} initialOpen>
        <label className="orientation-toggle boundary-toggle" title={canShowBoundary ? undefined : t('noBoundaryMarkers')}>
          <input type="checkbox" checked={canShowBoundary && showBoundary} disabled={!canShowBoundary}
            onChange={(event) => toggleBoundary(event.currentTarget.checked)}/>
          {t('showBoundaryMarkers')}
        </label>
        <BoundaryEditor key={project.mesh} project={project} groups={groups} dimension={dimension} selected={selected}
          select={select} targets={boundaryTargets} setTargets={setBoundaryTargets}
          highlighted={boundaryFocus} highlight={highlightBoundary}
          perform={perform} disabled={disabled} curveChange={curveChange} openCurve={openCurve}/>
      </InspectorSection>
      <SavedCaseSection title={t('materialsSection')} icon={<Box size={16}/>} fields={['materials']}
        project={project} perform={perform} disabled={disabled}>
        {(draft, change, editing) => <>
          {canAddInclusion && <button className="button" type="button" disabled={disabled || editing}
            onClick={openInclusion}><Plus size={15}/> {t('addInclusion')}</button>}
          <MaterialSettings data={draft.materials} groups={regions} disabled={disabled}
            change={(materials) => change({ ...draft, materials: materials as Case['materials'] })}/>
        </>}
      </SavedCaseSection>
      <SavedCaseSection title={t('calculationSettings')} icon={<Settings2 size={16}/>} fields={['mesh', 'time', 'output', 'stability']}
        project={project} perform={perform} disabled={disabled}
        extra={<NodalMass key={project.mesh} project={project}/>}>
        {(draft, change) => <CalculationSettings data={draft} change={(value) => change(value as Case)} disabled={disabled} summary={project.summary}/>}
      </SavedCaseSection>
    </>}
  </div>;
}

function SavedCaseSection({ project, perform, disabled, title, icon, children, extra, fields }: {
  project: Project; perform: Action; disabled: boolean; title: string; icon: ReactNode; extra?: ReactNode;
  fields: ('materials' | 'mesh' | 'time' | 'output' | 'stability')[];
  children: (draft: Case, change: (data: Case) => void, editing: boolean) => ReactNode;
}) {
  const { t } = useLanguage();
  const [edit, setEdit] = useState<{ draft: Case; base: Case; revision: number }>();
  const saved = project.case!;
  const draft = edit?.draft ?? saved;
  function change(updated: Case) {
    setEdit({ draft: updated, base: edit?.base ?? saved, revision: edit?.revision ?? project.revision });
  }
  async function save() {
    if (!edit) return;
    const changed = fields.filter((key) => JSON.stringify(edit.base[key]) !== JSON.stringify(draft[key]));
    if (!changed.length) {
      setEdit(undefined);
      return;
    }
    const unchanged = edit.base.mesh.path === saved.mesh.path
      && changed.every((key) => JSON.stringify(edit.base[key]) === JSON.stringify(saved[key]));
    const updates = Object.fromEntries(changed.map((key) => [key, draft[key]]));
    const args = unchanged ? { case: { ...saved, ...updates }, revision: project.revision }
      : { case: draft, revision: edit.revision };
    if (await perform('save_case', args, t('parametersSaved'))) setEdit(undefined);
  }
  return <InspectorSection title={title} icon={icon}>
    <div className="form-stack">
      {children(draft, change, !!edit)}
      <button className="button" type="button" disabled={disabled || !edit} onClick={() => void save()}><Check size={15}/> {t('saveParameters')}</button>
      {edit && <button className="button" type="button" disabled={disabled}
        onClick={() => setEdit(undefined)}>{t('discardChanges')}</button>}
      {extra}
    </div>
  </InspectorSection>;
}

export function Runs({ project, perform, disabled }: { project: Project; perform: Action; disabled: boolean }) {
  const { t, number, dateLocale } = useLanguage();
  const [selected, setSelected] = useState('');
  const [detail, setDetail] = useState<'log' | 'charts'>('log');
  const previewHint = useId();
  const latest = project.runs[0];
  const run = project.runs.find((item) => item.run_id === selected)
    ?? (latest?.state === 'queued' ? project.runs.find((item) => item.state === 'running') : undefined) ?? latest;
  const running = run?.state === 'running';
  return <section className="main-pane runs-pane">
    <header className="pane-head"><div><FileText size={18}/><h2>{t('runs')}</h2></div><span className="count">{project.runs.length}</span></header>
    {!project.runs.length ? <div className="empty-panel"><FileText size={35}/><p>{t('noRuns')}</p></div> : <>
      <div className="runs-list">{project.runs.map((item) => <button className={item.run_id === run.run_id ? 'run-row current' : 'run-row'} key={item.run_id} onClick={() => setSelected(item.run_id)}>
        <span className={`status-dot ${item.state}`}/><span className="run-name" title={item.run_id}>{item.grain_configuration?.name ?? item.run_id.slice(0, 10)}</span><span>{t(item.state)}</span>
        {item.modified_at && <time>{new Date(item.modified_at * 1000).toLocaleString(dateLocale)}</time>}<ChevronRight size={15}/>
      </button>)}</div>
      <div className="run-detail"><div className="run-toolbar">
        <div className="run-switch" role="group" aria-label={t('runView')}>
          <button type="button" className="button compact" aria-pressed={detail === 'log'}
            onClick={() => setDetail('log')}><FileText size={14}/> {t('solverLog')}</button>
          <button type="button" className="button compact" aria-pressed={detail === 'charts'}
            onClick={() => setDetail('charts')}><TrendingUp size={15}/> {t('runCharts')}</button>
        </div>
        {(running || ((run.state === 'succeeded' || run.partial) && run.pvd_path)) && <div className="run-view-output">
          <button type="button" className="button primary" disabled={disabled || (running && run.preview_step === undefined)}
            aria-describedby={running ? previewHint : undefined}
            onClick={() => void perform(running ? 'preview_result' : 'open_result', { run_id: run.run_id }, t('openingParaView'))}><ExternalLink size={15}/> {t(run.partial ? 'openPartialFrames' : 'openParaView')}</button>
          {running && <small id={previewHint}>{run.preview_step === undefined ? t('waitingForFrame')
            : <>{t('lastSavedFrameStep')} <span className="mono">{number.format(run.preview_step)}</span></>}</small>}
        </div>}
      </div>
        {detail === 'charts' ? <RunPlots key={run.run_id} project={project.path} run={run} runs={project.runs}/> : <>
          {run.error && <p className="inline-error">{stabilityMessage(run.error, t)}</p>}
          <SolverLog key={run.run_id} project={project} run={run} perform={perform} disabled={disabled}/>
          <RunFiles run={run}/>
        </>}
      </div>
    </>}
  </section>;
}

function elapsedTime(seconds: number) {
  return [Math.floor(seconds / 3600), Math.floor(seconds / 60) % 60, seconds % 60]
    .map((part) => String(part).padStart(2, '0')).join(':');
}

function SolverLog({ project, run, perform, disabled }: { project: Project; run: Run; perform: Action; disabled: boolean }) {
  const path = project.path;
  const saved = project.case;
  const integration = saved?.mesh.default_integration as { rule?: string; hourglass?: number } | undefined;
  const stiffness = integration?.hourglass ?? 0;
  const retryAvailable = saved && integration?.rule === 'reduced' && stiffness > 0 && Number.isFinite(stiffness * 3)
    && run.revision === project.revision;
  const { t, number, timeNumber } = useLanguage();
  const [output, setOutput] = useState<RunConsole>();
  const [error, setError] = useState('');
  const log = useRef<HTMLPreElement>(null);
  const running = run.state === 'running';
  const follow = useRef(running);
  const runId = run.run_id;
  useEffect(() => {
    let active = true;
    let timer: number | undefined;
    async function read() {
      try {
        const next = await api<RunConsole>('run_console', { project: path, run_id: runId });
        if (active) { setOutput(next); setError(''); }
      } catch (error) {
        if (active) setError(String(error));
      }
      if (active && running) timer = window.setTimeout(read, 500);
    }
    void read();
    return () => { active = false; window.clearTimeout(timer); };
  }, [path, runId, running]);
  useLayoutEffect(() => {
    const element = log.current;
    if (element && follow.current) element.scrollTop = element.scrollHeight;
  }, [output?.text]);

  const seconds = output?.elapsed_seconds;
  const completed = output?.completed_step;
  const step = completed ?? output?.saved_step;
  const total = output?.total_steps;
  const simulationTime = output?.simulation_time;
  const timeStep = output?.time_step;
  const endTime = output?.end_time;
  const idle = running ? output?.log_idle_seconds : undefined;
  const showIdle = idle !== undefined && idle >= 5;
  const finishing = running && completed !== undefined && completed === total;
  return <>
    {(running || completed !== undefined) && <div className="run-progress">
      <div className="run-activity">
        <span>{running ? <LoaderCircle size={14} className="spin" aria-hidden="true"/> : <span className={`status-dot ${run.state}`} aria-hidden="true"/>}
          {t(finishing ? 'runFinishing' : run.state)}
          {running && seconds !== undefined && <time className="mono" aria-label={t('runElapsed')} title={t('runElapsed')}>{elapsedTime(seconds)}</time>}</span>
        {step !== undefined && <span>{t(completed === undefined ? 'lastSavedFrameStep' : 'completedStep')}
          <strong className="mono">{number.format(step)}</strong>
          {total !== undefined && <> {t('ofSteps')} <span className="mono">{number.format(total)}</span></>}</span>}
      </div>
      <progress className="solver-progress" aria-label={t('runProgress')} value={completed} max={total}/>
      {(simulationTime !== undefined || showIdle) && <div className="run-activity">
        {simulationTime !== undefined && <span>{t('simulationTime')}
          <strong className="mono">{timeNumber.format(simulationTime)}{endTime !== undefined && ` / ${timeNumber.format(endTime)}`} {t('secondsUnit')}</strong></span>}
        {timeStep !== undefined && <span title={t('simulationTimeStep')}>Δt <span className="mono">{timeNumber.format(timeStep)} {t('secondsUnit')}</span></span>}
        {showIdle && <span>{t('logIdle')} <time className="mono">{elapsedTime(idle)}</time></span>}
      </div>}
    </div>}
    {output?.text.includes('STABILITY STOP') && output.text.includes(' HOURGLASS ') && <>
      <p role="status">{t('hgRetry')}</p>
      {retryAvailable && <button className="button compact" type="button" disabled={disabled} onClick={() =>
        void perform('save_case', { revision: project.revision, case: { ...saved, mesh: { ...saved.mesh,
          default_integration: { ...integration, hourglass: stiffness * 3 } } } }, t('parametersSaved'))}>{t('tripleHourglass')}</button>}
    </>}
    {error && <p className="inline-error" role="status">{error}</p>}
    <pre ref={log} className="log" tabIndex={0} aria-label={t('solverLog')} onScroll={(event) => {
      const { scrollHeight, scrollTop, clientHeight } = event.currentTarget;
      follow.current = scrollHeight - scrollTop - clientHeight <= 8;
    }}>{output?.text || (running ? t('waitingForLog') : t('emptyLog'))}</pre>
  </>;
}

function RunFiles({ run }: { run: Run }) {
  const { t } = useLanguage();
  return <dl className="run-files">{([['PVD', run.pvd_path], ['CSV', run.csv_path], [t('log'), run.log_path]] as const).map(([label, path]) => path && <div key={label}>
    <dt>{label}</dt><dd title={path}>{path}</dd>
  </div>)}</dl>;
}

export function Chat({ project, settings, busy, perform, extensions }: {
  project: Project;
  settings?: Pick<Settings, 'model' | 'models' | 'reasoning_effort'>;
  busy: boolean;
  perform: Action;
  extensions: () => void;
}) {
  const { t } = useLanguage();
  const [message, setMessage] = useState('');
  const bottom = useRef<HTMLDivElement>(null);
  const items = project.chat.items;
  const { model = '', models = [], reasoning_effort = 'low' } = settings ?? {};
  const efforts = models.find(({ id }) => id === model)?.reasoning_efforts ?? [];
  const blocked = busy || project.chat.active || !settings;
  const modelGroups = [
    { label: t('savedModel'), options: model && !models.some(({ id }) => id === model) ? [{ value: model, label: model }] : [] },
    ...(['free', 'paid'] as const).map((billing) => ({
      label: t(billing === 'free' ? 'freeModels' : 'paidModels'),
      options: models.filter((option) => option.billing === billing).map(({ id, label }) => ({ value: id, label })),
    })),
  ];
  useEffect(() => { bottom.current?.scrollIntoView({ block: 'nearest' }); }, [items.length]);
  async function submit(event: FormEvent) {
    event.preventDefault();
    if (!blocked && message.trim() && await perform('send_chat', { prompt: message.trim() })) setMessage('');
  }
  return <section className="chat-panel" aria-label={t('chatWithGlm')}>
    <div className="chat-head">
      <Dropdown className="chat-model" label={t('model')} value={model} groups={modelGroups} disabled={blocked || !models.length}
        leading={<span className={project.chat.active ? 'status-dot running' : 'status-dot'} aria-hidden="true"/>}
        onSelect={(model) => void perform('save_settings', { settings: { model } })}/>
      {!!efforts.length && <Dropdown<ReasoningEffort> className="chat-effort" label={t('reasoningEffort')}
        value={reasoning_effort} options={efforts.map((effort) => ({ value: effort, label: effort }))}
        leading={<Brain size={14} aria-hidden="true"/>} disabled={blocked}
        onSelect={(effort) => void perform('save_settings', { settings: { reasoning_effort: effort } })}/>}
      <button type="button" className="button compact chat-new" aria-label={t('newChat')} title={t('clearChatHistory')}
        disabled={busy || project.chat.active || !items.length} onClick={() => void perform('reset_chat')}>
        <Trash2 size={15} aria-hidden="true"/>
      </button>
      <button className="button compact chat-extensions" aria-label={t('extensions')} title={t('extensions')} onClick={extensions}>
        <Plug size={15}/><span>{t('extensions')}</span>
      </button>
    </div>
    <div className="message-list" aria-live="polite">
      {!items.length && <div className="chat-intro"><p>{t('chatIntro')}</p><button className="button" onClick={() => setMessage(t('checkCasePrompt'))}>{t('checkCase')}</button></div>}
      {items.map((item, index) => {
        if (item.kind === 'session') return null;
        if (item.kind === 'tool' || item.kind === 'result') return <details key={index} className={`tool-event ${item.error ? 'failed' : ''}`}>
          <summary><ChevronRight size={12}/><span>{item.kind === 'tool' ? t('toolCall') : t('toolReply')} {item.title?.replace(/^mcp__project__/, '')}</span></summary><pre>{item.text}</pre></details>;
        return <article className={`message ${item.kind}`} key={index}><h4>{item.kind === 'assistant' ? 'GLM' : item.kind === 'user' ? t('you') : t('dshError')}</h4><p>{item.text.replaceAll('**', '').replaceAll('`', '')}</p></article>;
      })}
      {project.chat.active && <div className="chat-wait"><LoaderCircle size={15} className="spin"/> {t('modelWorking')}</div>}
      <div ref={bottom}/>
    </div>
    <form className="composer" onSubmit={submit}><textarea aria-label={t('messageForGlm')} placeholder={t('messageForGlm')} value={message} onChange={(event) => setMessage(event.target.value)} onKeyDown={(event) => {
      if (event.key === 'Enter' && !event.shiftKey && !blocked && !event.nativeEvent.isComposing) { event.preventDefault(); event.currentTarget.form?.requestSubmit(); }
    }}/><button type="submit" className="button primary" title={t('send')} aria-label={t('send')} disabled={!message.trim() || blocked}><ArrowUp size={19}/></button></form>
  </section>;
}

type EditableSettings = Pick<Settings, 'language' | 'fem_root' | 'solver' | 'gmsh' | 'paraview' | 'dsh'>;

export function SettingsPanel({ value, busy, onSave }: {
  value: Settings; busy: boolean; onSave: (settings: EditableSettings, key?: string | null) => void;
}) {
  const { t } = useLanguage();
  const [settings, setSettings] = useState<EditableSettings>(() => ({
    language: value.language,
    fem_root: value.fem_root,
    solver: value.solver,
    gmsh: value.gmsh,
    paraview: value.paraview,
    dsh: value.dsh,
  }));
  const [key, setKey] = useState('');
  const [forgetKey, setForgetKey] = useState(false);
  const [pasteError, setPasteError] = useState('');
  const keyHint = value.zai_key_source === 'saved' ? t('keySaved')
    : value.zai_key_source === 'environment' ? t('environmentKey') : t('enterKey');
  const fields: { name: 'fem_root' | 'solver' | 'gmsh' | 'paraview' | 'dsh'; label: string; kind: 'directory' | 'executable' }[] = [
    { name: 'fem_root', label: t('femRoot'), kind: 'directory' }, { name: 'solver', label: t('solverBinary'), kind: 'executable' },
    { name: 'gmsh', label: 'Gmsh', kind: 'executable' }, { name: 'paraview', label: 'ParaView', kind: 'executable' },
    { name: 'dsh', label: 'DeepSeek Harness', kind: 'executable' },
  ];
  async function pasteKey() {
    setPasteError('');
    try {
      const text = (await readText())?.trim();
      if (text) setKey(text);
      else setPasteError(t('clipboardEmpty'));
    } catch {
      setPasteError(t('clipboardUnavailable'));
    }
  }
  return <form className="form-stack" onSubmit={(event) => {
    event.preventDefault();
    if (!busy) onSave(settings, forgetKey ? null : key.trim() || undefined);
  }}>
    <Dropdown<Language> field label={t('language')} value={settings.language} disabled={busy}
      onSelect={(language) => setSettings({ ...settings, language })}
      options={[{ value: 'ru', label: 'Русский', lang: 'ru' }, { value: 'en', label: 'English', lang: 'en' }]}/>
    {fields.map((field) => <label key={field.name}>{field.label}<div className="field-with-button">
      <input value={settings[field.name]} placeholder={field.name === 'solver' ? t('solverPathHint') : undefined} onChange={(event) => setSettings({ ...settings, [field.name]: event.target.value })}/>
      <button className="button" type="button" onClick={async () => { const path = await choosePath(field.kind); if (path) setSettings({ ...settings, [field.name]: path }); }}>{t('choose')}</button>
    </div></label>)}
    <div>
      {!value.zai_key_source && <p className="inline-error" role="alert">{t('restartSettingsService')}</p>}
      <label htmlFor="zai-key">{t('zaiKey')}</label>
      <div className="field-with-button key-field">
        <input id="zai-key" type="password" autoComplete="off" spellCheck={false} value={key} placeholder={keyHint}
          disabled={busy || forgetKey} onChange={(event) => { setKey(event.target.value); setPasteError(''); }}
          onKeyDown={(event) => {
            if ((event.ctrlKey || event.metaKey) && event.code === 'KeyV') {
              event.preventDefault();
              void pasteKey();
            }
          }}/>
        <button type="button" className="button" disabled={busy || forgetKey} onClick={() => void pasteKey()}>{t('pasteKey')}</button>
      </div>
      {pasteError && <p className="inline-error" role="alert">{pasteError}</p>}
    </div>
    {value.zai_key_source === 'saved' && <label className="check-inline">
      <input type="checkbox" checked={forgetKey} disabled={busy} onChange={(event) => setForgetKey(event.target.checked)}/> {t('forgetKey')}
    </label>}
    <footer className="form-footer"><button className="button primary" disabled={busy}><Check size={16}/> {t('save')}</button></footer>
  </form>;
}

export function ExtensionsPanel({ project, perform, disabled }: { project: Project; perform: Action; disabled: boolean }) {
  const { t } = useLanguage();
  const [add, setAdd] = useState(false);
  const [draft, setDraft] = useState<Extension>({ name: '', command: '', args: [], url: '', transport: 'stdio' });
  const [argumentLines, setArgumentLines] = useState('');
  const [check, setCheck] = useState<Extension | null>(null);
  const [error, setError] = useState('');
  const [checking, setChecking] = useState(false);
  const spec = { ...draft, args: argumentLines.split('\n').filter((arg) => arg !== '') };
  async function inspect() {
    setCheck(null); setError(''); setChecking(true);
    try { setCheck(await api<Extension>('probe_mcp', { project: project.path, spec })); }
    catch (problem) { setError(String(problem)); }
    finally { setChecking(false); }
  }
  return <div className="extensions">
    <div className="section-title"><h3>{t('skills')}</h3><button className="button compact" disabled={disabled} onClick={async () => { const folder = await choosePath('directory'); if (folder) void perform('add_skill', { folder }, t('skillAdded')); }}><Plus size={15}/> {t('addSkill')}</button></div>
    {project.skills.length ? <ul className="ext-list">{project.skills.map((skill) => <li key={skill.name}><strong>{skill.name}</strong><p>{skill.description}</p></li>)}</ul> : <p className="muted">{t('skillFolderHint')}</p>}
    <div className="section-title mcp-title"><h3>{t('mcpServers')}</h3><button className="button compact" onClick={() => setAdd(!add)}><Plus size={15}/> {t('addMcp')}</button></div>
    <div className="built-in">{t('projectOperations')} <span>{t('builtInMcp')}</span></div>
    <ul className="ext-list">{project.extensions.map((item) => <li key={item.name}>
      <label className="switch-row"><strong>{item.name}</strong><input type="checkbox" checked={!!item.enabled} disabled={disabled} onChange={(event) => void perform('set_mcp', { name: item.name, enabled: event.target.checked }, t('connectionUpdated'))}/></label>
      <p>{item.tools?.map((tool) => tool.name).join(', ') || item.transport}</p>
    </li>)}</ul>
    {add && <form className="form-stack mcp-form" onSubmit={async (event) => {
      event.preventDefault();
      if (await perform('add_mcp', { spec }, t('mcpConnected'))) { setAdd(false); setCheck(null); }
    }} onChange={() => { setCheck(null); setError(''); }}>
      <label>{t('name')}<input value={draft.name} required placeholder="mesh-tools" onChange={(event) => setDraft({ ...draft, name: event.target.value })}/></label>
      <Dropdown<Extension['transport']> field label={t('transport')} value={draft.transport}
        options={[{ value: 'stdio', label: t('localCommand') }, { value: 'streamable-http', label: 'Streamable HTTP' }]}
        onSelect={(transport) => {
          setCheck(null); setError('');
          setDraft({ ...draft, transport });
        }}/>
      {draft.transport === 'stdio' ? <><label>{t('command')}<input value={draft.command} required onChange={(event) => setDraft({ ...draft, command: event.target.value })}/></label><label>{t('argsPerLine')}<textarea rows={3} value={argumentLines} onChange={(event) => setArgumentLines(event.target.value)}/></label></>
        : <label>{t('serverUrl')}<input type="url" required value={draft.url} onChange={(event) => setDraft({ ...draft, url: event.target.value })}/></label>}
      {check && <div className="probe-result"><Check size={16}/> {check.tools?.map((tool) => tool.name).join(', ') || t('noMcpTools')}</div>}
      {error && <p className="inline-error"><CircleAlert size={16}/>{error}</p>}
      <footer className="form-footer"><button type="button" className="button" disabled={checking || !draft.name} onClick={() => void inspect()}>{checking ? t('checking') : t('check')}</button>
        <button className="button primary" disabled={disabled || checking || !check}><Plug size={15}/> {t('connect')}</button></footer>
    </form>}
  </div>;
}
