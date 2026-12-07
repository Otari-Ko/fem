import { useEffect, useId, useRef, useState, type FormEvent } from 'react';
import { Check, Pencil, Plus, Trash2 } from 'lucide-react';
import type { Axis, Boundary, Case, Group, Point, Project } from './api';
import BoundaryDetails from './BoundaryDetails';
import { updateCurveReference, type CurveChange } from './curveEditing';
import { boundaryRows } from './boundaryRows';
import Dropdown from './Dropdown';
import { ParameterCheck, ParameterField, ParameterLabel } from './ParameterHelp';
import { useLanguage } from './language';
import type { Action } from './Panels';

const AXES: Axis[] = ['x', 'y', 'z'];
type ConditionKind = 'dirichlet' | 'pressure' | 'periodic';
type BoundaryEdit = Omit<Boundary, 'group'> & { groups?: string[] };
type Draft = { original: string; condition: BoundaryEdit };
type BoundaryRemovals = { conditions: Boundary[]; indices: Set<number> };

function profileDefaults(axis: Axis, bounds: number[] | undefined) {
  const index = AXES.indexOf(axis);
  const start = bounds?.[index] ?? 0;
  const length = (bounds?.[index + 3] ?? 1) - start;
  return { axis, origin: String(start), length: String(length > 0 ? length : 1) };
}

export default function BoundaryEditor({ project, groups, dimension, selected, select, targets, setTargets, perform, disabled,
  curveChange, openCurve, highlighted, highlight }: {
  project: Project; groups: Group[]; dimension: number; selected: string; select: (group: string) => void;
  targets?: string[]; setTargets: (groups: string[] | undefined) => void;
  perform: Action; disabled: boolean; curveChange?: CurveChange; openCurve: (name?: string) => void;
  highlighted?: readonly number[]; highlight?: (indices: number[], toggle?: boolean) => void;
}) {
  const { t, curveName, number } = useLanguage();
  const availableAxes = AXES.slice(0, dimension);
  const [kind, setKind] = useState<ConditionKind>('dirichlet');
  const [axes, setAxes] = useState<Axis[]>(availableAxes);
  const [displacement, setDisplacement] = useState('0');
  const [vectorEnabled, setVectorEnabled] = useState(false);
  const [vector, setVector] = useState({ x: '0', y: '0', z: '0' });
  const [pressure, setPressure] = useState('1');
  const [gradient, setGradient] = useState<string[][]>(() => AXES.map(() => AXES.map(() => '0')));
  const [tolerance, setTolerance] = useState('');
  const [amplitude, setAmplitude] = useState('');
  const [profileEnabled, setProfileEnabled] = useState(false);
  const [profile, setProfile] = useState(() => profileDefaults('y', project.summary?.bounds));
  const [editing, setEditing] = useState<{ index: number; original: string }>();
  const [expandedRow, setExpandedRow] = useState<string>();
  const [drafts, setDrafts] = useState(new Map<number, Draft>());
  const [editError, setEditError] = useState('');
  const [removals, setRemovals] = useState<BoundaryRemovals>();
  const removalQueue = useRef<BoundaryRemovals | null>(null);
  const form = useRef<HTMLFormElement>(null);
  const formHeading = useId();
  const conditions = project.case?.boundary_conditions?.boundary ?? [];
  const visibleConditions = removals?.conditions ?? conditions;
  const rows = boundaryRows(visibleConditions);
  const curves = project.case?.boundary_conditions?.amplitudes ?? {};
  const active = (targets ?? [selected]).filter((name) => groups.some((group) => group.name === name));
  const selectedCurve = Object.hasOwn(curves, amplitude) ? amplitude : '';
  const selectedAxes = availableAxes.filter((axis) => axes.includes(axis));
  const scaled = kind === 'dirichlet' && profileEnabled;
  const length = Number(profile.length);
  const profileEnd = Number(profile.origin) + length;
  const lengthUnit = t(project.summary?.length_unit === 'mm' ? 'rulerMillimeters' : 'rulerMeshUnits');
  const invalidLength = scaled && profile.length !== '' && !(length > 0 && Number.isFinite(length));
  const currentValue = kind === 'pressure' ? pressure : displacement;
  const useVector = kind === 'dirichlet' && vectorEnabled;
  const periodic = kind === 'periodic';
  const matrix = availableAxes.map((_, i) => availableAxes.map((_, j) => gradient[i][j]));
  const validPeriodic = !!selectedCurve && matrix.every((row) => row.every((v) => v.trim() && Number.isFinite(Number(v))))
    && (tolerance === '' || Number(tolerance) > 0 && Number.isFinite(Number(tolerance)));

  function snapshot(indices: number[]) {
    return JSON.stringify(indices.map((index) => conditions[index]));
  }

  useEffect(() => {
    if (!curveChange) return;
    const { name, previousName } = curveChange;
    setAmplitude((current) => previousName === undefined || current === previousName ? name : current);
    if (previousName === undefined) return;
    const rename = (original: string) => JSON.stringify((JSON.parse(original) as Boundary[])
      .map((entry) => updateCurveReference(entry, curveChange)));
    setEditing((current) => current && { ...current, original: rename(current.original) });
    setDrafts((current) => new Map([...current].map(([index, draft]) => [index, {
      original: rename(draft.original), condition: updateCurveReference(draft.condition, curveChange),
    }])));
  }, [curveChange]);

  function edit({ indices, groups, condition: saved }: ReturnType<typeof boundaryRows>[number]) {
    const draft = drafts.get(indices[0]);
    const condition = draft?.condition ?? saved;
    if (condition.kind !== 'pressure' && condition.kind !== 'dirichlet' && condition.kind !== 'periodic') return;
    const partitions = project.summary?.surface_partitions ?? {};
    const leaves = (group: string): string[] => Object.hasOwn(partitions, group)
      ? partitions[group].flatMap(leaves) : [group];
    setEditing({ index: indices[0], original: draft?.original ?? snapshot(indices) });
    setTargets([...new Set((draft?.condition.groups ?? groups).flatMap(leaves))]);
    setEditError('');
    select(saved.group ?? '');
    highlight?.(indices);
    setKind(condition.kind);
    setAmplitude(condition.amplitude ?? '');
    if (condition.kind === 'periodic') {
      setGradient(AXES.map((_, i) => AXES.map((_, j) => String(condition.H?.[i]?.[j] ?? 0))));
      setTolerance(String(condition.tolerance ?? ''));
    } else if (condition.kind === 'pressure') {
      setPressure(String(condition.value ?? 0));
    } else {
      setAxes(availableAxes.filter((axis) => condition.fix?.includes(axis)));
      const value = condition.value ?? 0;
      setVectorEnabled(Array.isArray(value));
      const firstAxis = availableAxes.find((axis) => condition.fix?.includes(axis)) ?? 'x';
      setDisplacement(String(Array.isArray(value) ? value[AXES.indexOf(firstAxis)] : value));
      const [x, y, z] = Array.isArray(value) ? value : [value, value, value];
      setVector({ x: String(x), y: String(y), z: String(z) });
      const scale = condition.coordinate_scale;
      setProfileEnabled(!!scale);
      setProfile(scale ? { axis: scale.axis, origin: String(scale.origin ?? 0), length: String(scale.length) }
        : profileDefaults('y', project.summary?.bounds));
    }
    requestAnimationFrame(() => form.current?.scrollIntoView({ block: 'nearest' }));
  }

  async function submit(event: FormEvent) {
    event.preventDefault();
    if (disabled || !project.case || (periodic ? !validPeriodic : !active.length)) return;
    if (!periodic && (useVector ? selectedAxes.some((axis) => vector[axis] === '' || !Number.isFinite(Number(vector[axis])))
      : currentValue === '' || !Number.isFinite(Number(currentValue)))) return;
    const condition: BoundaryEdit = periodic
      ? { kind, H: matrix.map((row) => row.map(Number)), ...(tolerance ? { tolerance: Number(tolerance) } : {}) }
      : { kind, groups: active, value: Number(currentValue) };
    if (useVector) condition.value = AXES.map((axis) => Number(vector[axis])) as Point;
    if (selectedCurve) condition.amplitude = selectedCurve;
    if (kind === 'dirichlet') {
      if (!selectedAxes.length) return;
      condition.fix = selectedAxes;
      if (scaled) {
        const origin = Number(profile.origin);
        if (profile.origin === '' || !Number.isFinite(origin) || !(length > 0 && Number.isFinite(length))) return;
        condition.coordinate_scale = { axis: profile.axis, origin, length };
      }
    }
    if (editing) {
      const indices = rows.find((row) => row.indices[0] === editing.index)?.indices;
      if (!indices || snapshot(indices) !== editing.original) {
        setEditError(t('boundaryChangedElsewhere'));
        return;
      }
      setDrafts((current) => new Map(current).set(editing.index, { original: editing.original, condition }));
      setEditing(undefined);
      setTargets(undefined);
      setEditError('');
      return;
    }
    if (await perform('apply_boundary_conditions', { conditions: [condition], revision: project.revision },
      t('boundaryAdded'))) setTargets(undefined);
  }

  async function applyDrafts() {
    const ordered = [...drafts].sort(([a], [b]) => a - b);
    const byIndex = new Map(rows.map(({ indices }) => [indices[0], indices]));
    if (ordered.some(([index, draft]) => {
      const indices = byIndex.get(index);
      return !indices || snapshot(indices) !== draft.original;
    })) {
      setEditError(t('boundaryChangedElsewhere'));
      return;
    }
    setEditError('');
    if (await perform('apply_boundary_conditions', {
      conditions: ordered.map(([, draft]) => draft.condition),
      replace_ids: ordered.map(([index]) => index + 1), revision: project.revision,
    }, t('boundaryEditsApplied'))) setDrafts(new Map());
  }

  async function saveRemovals(batch: BoundaryRemovals, base: Case, revision: number) {
    let saved = new Set<number>();
    try {
      while (saved.size < batch.indices.size) {
        const indices = batch.indices;
        const boundary = batch.conditions.filter((_, index) => !indices.has(index));
        const next = { ...base, boundary_conditions: { ...base.boundary_conditions, boundary } };
        if (!await perform('save_case', { case: next, revision }, t('boundaryRemoved'))) break;
        saved = indices;
        revision += 1;
      }
    } finally {
      if (saved.size) {
        if (editing && saved.has(editing.index)) setTargets(undefined);
        setEditing((current) => {
          if (!current || saved.has(current.index)) return undefined;
          const removedBefore = [...saved].filter((index) => index < current.index).length;
          return { ...current, index: current.index - removedBefore };
        });
        setDrafts((current) => new Map([...current].flatMap(([index, draft]) => {
          if (saved.has(index)) return [];
          const removedBefore = [...saved].filter((removed) => removed < index).length;
          return [[index - removedBefore, draft] as const];
        })));
      }
      removalQueue.current = null;
      setRemovals(undefined);
    }
  }

  function remove(indices: number[]) {
    const activeBatch = removalQueue.current;
    if (activeBatch) {
      activeBatch.indices = new Set([...activeBatch.indices, ...indices]);
      setRemovals({ ...activeBatch });
      return;
    }
    if (disabled || !project.case) return;
    // Keep row indices anchored to the same snapshot until the queue drains.
    const batch = { conditions, indices: new Set(indices) };
    removalQueue.current = batch;
    setRemovals({ ...batch });
    void saveRemovals(batch, project.case, project.revision);
  }

  return <div>
    <div className="boundary-list">{rows.map((row) => {
      const { indices, groups: faces, condition } = row;
      const index = indices[0];
      const label = condition.kind === 'periodic' ? t('periodicCell') : faces.join(', ');
      const key = `${label}-${index}`;
      const detailsId = `${formHeading}-details-${index}`;
      const supported = ['dirichlet', 'pressure', 'periodic'].includes(condition.kind);
      const expanded = supported && expandedRow === key;
      const focused = highlighted?.includes(index) ?? false;
      const removing = indices.some((member) => removals?.indices.has(member));
      function toggleDetails() {
        if (!supported) return;
        setExpandedRow((current) => current === key ? undefined : key);
        if (highlight) highlight(indices);
        else select(condition.group ?? '');
      }
      return <div className={`boundary-row${editing?.index === index ? ' editing' : ''}${removing ? ' removing' : ''}${focused ? ' highlighted' : ''}${drafts.has(index) ? ' staged' : ''}`}
        aria-busy={removing || undefined} key={key}>
        <div className="boundary-row-header">
          <button type="button" className="plain-link boundary-name" aria-pressed={highlight ? focused : undefined}
            aria-expanded={supported ? expanded : undefined} aria-controls={expanded ? detailsId : undefined}
            onClick={(event) => {
              if (event.detail > 1 && supported) return;
              if (highlight) highlight(indices, true);
              else select(condition.group ?? '');
            }} onDoubleClick={toggleDetails}
            onKeyDown={(event) => {
              if (event.key !== 'Enter' || !supported) return;
              event.preventDefault();
              if (!event.repeat) toggleDetails();
            }} title={supported ? `${label} · ${t('boundaryDetailsHint')}` : label}>{label}</button>
          <div className="boundary-actions">
            <button type="button" className="icon-btn subtle" title={t('editBoundary')} aria-label={`${t('editBoundary')} ${label}`}
              disabled={disabled || !supported} onClick={() => edit(row)}><Pencil size={14}/></button>
            <button type="button" className="icon-btn subtle" title={t('removeBoundary')} aria-label={`${t('removeBoundary')} ${label}`}
              disabled={removing || disabled && !removals} onClick={() => remove(indices)}><Trash2 size={14}/></button>
          </div>
        </div>
        {expanded && <BoundaryDetails id={detailsId} condition={condition} axes={availableAxes}
          curves={curves} endTime={project.case?.time?.t_end} unit={lengthUnit}/>}
      </div>;
    })}</div>
    {drafts.size > 0 && <div className="boundary-edit-batch">
      <p role="status">{t('boundaryEditsReady')}</p>
      <div>
        <button type="button" className="button primary compact" disabled={disabled || !!editing}
          onClick={() => void applyDrafts()}>{t('applyBoundaryEdits')}</button>
        <button type="button" className="button subtle compact" disabled={disabled} onClick={() => {
          setDrafts(new Map()); setEditing(undefined); setTargets(undefined); setEditError('');
        }}>{t('discardChanges')}</button>
      </div>
    </div>}
    <form ref={form} className="form-stack boundary-form" aria-labelledby={formHeading} onSubmit={submit}>
      <h4 className="boundary-form-title" id={formHeading}>{t(editing ? 'editBoundary' : 'addBoundary')}</h4>
      <Dropdown<ConditionKind> field label={t('boundaryType')} help="boundaryType" value={kind} onSelect={(next) => {
        setKind(next);
        if (next === 'periodic' && !selectedCurve) setAmplitude(Object.keys(curves)[0] ?? '');
      }} disabled={disabled}
        options={[{ value: 'dirichlet', label: t('displacement') }, { value: 'pressure', label: t('pressure') },
          ...(['plane_strain', 'three_dimensional'].includes(String(project.case?.mesh.problem_type))
            ? [{ value: 'periodic' as const, label: t('periodicCell') }] : [])]}/>
      {!periodic && <Dropdown field label={t('boundaryTargets')} placeholder={t('chooseBoundaryTargets')} help="boundaryFace" values={active} onToggle={(group) => {
        setTargets(active.includes(group) ? active.filter((name) => name !== group) : [...active, group]);
      }} disabled={disabled}
        options={groups.map(({ name }) => ({ value: name, label: name }))}/>}
      {periodic ? <>
        <fieldset className="periodic-gradient"><legend>{t('periodicGradient')}</legend>
          {availableAxes.map((row, i) => <div key={row}>{availableAxes.map((col, j) =>
            <label key={col}>H<sub>{row}{col}</sub><input type="number" step="any" required aria-label={`H${row}${col}`}
              disabled={disabled} value={gradient[i][j]} onChange={(event) => {
                const value = event.currentTarget.value;
                setGradient((prev) => prev.map((line, r) => r === i ? line.map((v, c) => c === j ? value : v) : line));
              }}/></label>)}</div>)}
        </fieldset>
        <label className="field">{t('periodicTolerance')}<input type="number" step="any" min={0} value={tolerance}
          placeholder={t('automatic')} disabled={disabled} onChange={(event) => setTolerance(event.currentTarget.value)}/></label>
        <p className="muted">{t('periodicHint')}</p>
      </> : kind === 'pressure' ? <div>
        <ParameterField label={t('pressureValue')} topic="boundaryPressure"><input type="number" step="any" required disabled={disabled} value={pressure}
          onChange={(event) => setPressure(event.currentTarget.value)}/></ParameterField>
        <p className="muted boundary-hint">{t('pressureInward')}</p>
      </div> : <>
        <div className="bound-fields">
          <fieldset><legend><ParameterLabel label={t('components')} topic="boundaryComponents"/></legend><div className="segmented">
            {availableAxes.map((axis) => <button key={axis} type="button" disabled={disabled} aria-pressed={axes.includes(axis)}
              onClick={() => setAxes((previous) => previous.includes(axis) ? previous.filter((item) => item !== axis) : [...previous, axis])}>
              {axis.toUpperCase()}
            </button>)}
          </div></fieldset>
          {!useVector && <ParameterField label={t('displacement')} topic="boundaryDisplacement">
            <input type="number" step="any" required disabled={disabled} value={displacement}
              onChange={(event) => setDisplacement(event.currentTarget.value)}/>
          </ParameterField>}
        </div>
        <ParameterCheck label={t('differentAxisValues')} topic="boundaryByAxis"><input type="checkbox" checked={vectorEnabled} disabled={disabled}
          onChange={(event) => {
            const enabled = event.currentTarget.checked;
            if (enabled) setVector((current) => ({ ...current,
              ...Object.fromEntries(selectedAxes.map((axis) => [axis, displacement])),
            }));
            else setDisplacement(vector[selectedAxes[0] ?? 'x']);
            setVectorEnabled(enabled);
          }}/></ParameterCheck>
        {useVector && <div className="bound-fields">{selectedAxes.map((axis) => <ParameterField key={axis} label={axis.toUpperCase()} topic="boundaryAxisValue">
          <input type="number" step="any" required disabled={disabled} value={vector[axis]}
            onChange={(event) => setVector({ ...vector, [axis]: event.currentTarget.value })}/>
        </ParameterField>)}</div>}
        <ParameterCheck label={t('coordinateProfile')} topic="coordinateProfile"><input type="checkbox" checked={profileEnabled} disabled={disabled}
          onChange={(event) => setProfileEnabled(event.currentTarget.checked)}/></ParameterCheck>
        {scaled && <div className="form-stack profile-fields">
          <Dropdown<Axis> field label={t('profileAxis')} help="profileAxis" value={profile.axis} disabled={disabled}
            options={availableAxes.map((axis) => ({ value: axis, label: axis.toUpperCase() }))}
            onSelect={(axis) => setProfile(profileDefaults(axis, project.summary?.bounds))}/>
          <div className="bound-fields">
            <ParameterField label={`${t('profileOrigin')}, ${lengthUnit}`} topic="profileOrigin"><input type="number" step="any" required disabled={disabled} value={profile.origin}
              onChange={(event) => setProfile({ ...profile, origin: event.currentTarget.value })}/></ParameterField>
            <ParameterField label={`${t('profileLength')}, ${lengthUnit}`} topic="profileLength"><input type="number" step="any" required disabled={disabled} value={profile.length}
              aria-invalid={invalidLength} onChange={(event) => setProfile({ ...profile, length: event.currentTarget.value })}/></ParameterField>
          </div>
          {profile.origin !== '' && length > 0 && Number.isFinite(profileEnd) && <p className="muted">
            {t('profileEnd')} {profile.axis.toUpperCase()} = {number.format(profileEnd)} {lengthUnit}
          </p>}
          <p className={invalidLength ? 'inline-error' : 'muted boundary-hint'} role={invalidLength ? 'alert' : undefined}>
            {t(invalidLength ? 'profilePositiveLength' : 'profileFormula')}
          </p>
        </div>}
      </>}
      <div className="amplitude-fields">
        <Dropdown field label={t('amplitude')} help="boundaryAmplitude" value={selectedCurve} onSelect={setAmplitude} disabled={disabled}
          placeholder={periodic ? t('namedAmplitude') : undefined}
          options={[...(periodic ? [] : [{ value: '', label: t('constant') }]),
            ...Object.entries(curves).map(([name, curve]) => ({ value: name, label: curveName(name, curve?.type) }))]}/>
        <div className="curve-actions">
          {selectedCurve && <button className="icon-btn" type="button" disabled={disabled} title={t('editCurve')}
            aria-label={t('editCurve')} onClick={() => openCurve(selectedCurve)}><Pencil size={14}/></button>}
          <button className="icon-btn" type="button" disabled={disabled} title={t('newCurve')} aria-label={t('newCurve')}
            onClick={() => openCurve()}><Plus size={16}/></button>
        </div>
      </div>
      {editError && <p className="inline-error" role="alert">{editError}</p>}
      <div className="boundary-submit">
        {editing && <button className="button" disabled={disabled} type="button" onClick={() => {
          setEditing(undefined); setTargets(undefined); setEditError('');
        }}>{t('cancel')}</button>}
        <button className={editing ? 'button primary' : 'button'} disabled={disabled || (periodic ? !validPeriodic : !active.length) || invalidLength || kind === 'dirichlet' && !selectedAxes.length}>
          {editing ? <Check size={15}/> : <Plus size={15}/>} {t(editing ? 'stageBoundary' : 'addBoundary')}
        </button>
      </div>
    </form>
  </div>;
}
