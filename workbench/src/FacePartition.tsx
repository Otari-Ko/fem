import { useMemo, useState } from 'react';
import { Check, SplitSquareHorizontal } from 'lucide-react';
import { api, type Axis, type Preview } from './api';
import Dropdown from './Dropdown';
import { useLanguage } from './language';

const axes = ['x', 'y', 'z'] as const;
const planes = ['xy', 'xz', 'yz'] as const;
type Plane = typeof planes[number];
type Pair = [Axis, Axis];
type Point = [number, number];
type Pattern =
  | { kind: 'grid'; axes: Pair; counts: Point }
  | { kind: 'cuts'; axis: Axis; positions: number[] }
  | { kind: 'line'; axes: Pair; start: Point; end: Point }
  | { kind: 'circle'; axes: Pair; center: Point; radius: number };
type Partition = { group: string; pattern: Pattern; names?: string[] };
type Result = { parts: { name: string; facets: number; area: number }[]; crossing_facets: number | null };
type Field = 'count1' | 'count2' | 'u0' | 'v0' | 'u1' | 'v1' | 'radius';

function groupBounds(mesh: Preview | null, group: string) {
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  for (const entity of mesh?.surface ?? []) {
    if (!entity.groups.includes(group)) continue;
    for (const facet of entity.facets) for (const point of facet) {
      for (let i = 0; i < 3; i++) {
        min[i] = Math.min(min[i], point[i]);
        max[i] = Math.max(max[i], point[i]);
      }
    }
  }
  return Number.isFinite(min[0]) ? { min, max } : {
    min: mesh?.bounds?.slice(0, 3) ?? [0, 0, 0], max: mesh?.bounds?.slice(3) ?? [1, 1, 1],
  };
}

export default function FacePartition({ group, project, revision, mesh, disabled, onApply }: {
  group: string; project: string; revision: number; mesh: Preview | null; disabled: boolean;
  onApply: (partition: Partition) => Promise<void>;
}) {
  const { t, number } = useLanguage();
  const bounds = useMemo(() => groupBounds(mesh, group), [mesh, group]);
  const span = bounds.max.map((value, i) => value - bounds.min[i]);
  const ranked = [0, 1, 2].sort((a, b) => span[b] - span[a]);
  const [kind, setKind] = useState<Pattern['kind']>('grid');
  const [plane, setPlane] = useState<Plane>(() => ranked.slice(0, 2).sort().map((i) => axes[i]).join('') as Plane);
  const [axis, setAxis] = useState<Axis>(axes[ranked[0]]);
  const [values, setValues] = useState<Partial<Record<Field, string>>>({});
  const [cutText, setCuts] = useState('');
  const [nameText, setNames] = useState('');
  const [checking, setChecking] = useState(false);
  const [feedback, setFeedback] = useState<{ key: string; result?: Result; error?: string }>();
  const [u, v] = plane.split('') as Pair;
  const uIndex = axes.indexOf(u);
  const vIndex = axes.indexOf(v);
  const busy = checking || disabled;
  const defaults: Record<Field, number> = {
    count1: 2, count2: 2,
    u0: kind === 'circle' ? (bounds.min[uIndex] + bounds.max[uIndex]) / 2 : bounds.min[uIndex],
    v0: kind === 'circle' ? (bounds.min[vIndex] + bounds.max[vIndex]) / 2 : bounds.min[vIndex],
    u1: bounds.max[uIndex], v1: bounds.max[vIndex], radius: Math.min(span[uIndex], span[vIndex]) / 3,
  };
  const read = (field: Field) => values[field] === '' ? NaN : Number(values[field] ?? defaults[field]);
  const counts: Point = [read('count1'), read('count2')];
  const positions = cutText.trim().split(/[;\s]+/).filter(Boolean).map((token) => Number(token.replace(',', '.')));
  const start: Point = [read('u0'), read('v0')];
  const end: Point = [read('u1'), read('v1')];
  const projectedAxes: Pair = [u, v];
  const radius = read('radius');
  let pattern: Pattern;
  let valid: boolean;
  switch (kind) {
    case 'grid':
      pattern = { kind, axes: projectedAxes, counts };
      valid = counts.every((count) => Number.isInteger(count) && count >= 1 && count <= 12)
        && counts[0] * counts[1] >= 2 && counts[0] * counts[1] <= 24;
      break;
    case 'cuts':
      pattern = { kind, axis, positions };
      valid = positions.length > 0 && positions.length <= 23
        && positions.every((value, index) => Number.isFinite(value) && (!index || value > positions[index - 1]));
      break;
    case 'line':
      pattern = { kind, axes: projectedAxes, start, end };
      valid = [...start, ...end].every(Number.isFinite) && (start[0] !== end[0] || start[1] !== end[1]);
      break;
    case 'circle':
      pattern = { kind, axes: projectedAxes, center: start, radius };
      valid = start.every(Number.isFinite) && Number.isFinite(radius) && radius > 0;
  }
  const names = nameText.trim() ? nameText.split(';').map((name) => name.trim()) : undefined;
  const partition = { group, pattern, names };
  const key = JSON.stringify(partition);

  function field(name: Field, label: string, integer = false) {
    return <label>{label}<input name={name} type="number" step={integer ? 1 : 'any'} min={integer ? 1 : undefined}
      max={integer ? 12 : undefined} disabled={busy} value={values[name] ?? defaults[name]}
      onChange={(event) => setValues({ ...values, [name]: event.currentTarget.value })}/></label>;
  }

  async function inspect() {
    setChecking(true);
    try {
      const result = await api<Result>('split_surface', { project, revision, partition, preview: true });
      setFeedback({ key, result });
    } catch (error) {
      setFeedback({ key, error: String(error) });
    } finally {
      setChecking(false);
    }
  }

  return <form className="form-stack surface-partition" onSubmit={(event) => {
    event.preventDefault();
    if (valid && !busy) void onApply(partition);
  }}>
    <p>{t('face')} <strong>{group}</strong></p>
    <Dropdown<Pattern['kind']> field initialFocus label={t('partitionMethod')} disabled={busy} value={kind}
      options={[
        { value: 'grid', label: t('partitionGrid') },
        { value: 'cuts', label: t('partitionCuts') },
        { value: 'line', label: t('partitionLine') },
        { value: 'circle', label: t('partitionCircle') },
      ]}
      onSelect={(next) => { setKind(next); setValues({}); }}/>
    {kind === 'cuts' ? <>
      <Dropdown<Axis> field label={t('partitionAxis')} disabled={busy} value={axis}
        options={axes.map((value) => ({ value, label: value.toUpperCase() }))} onSelect={setAxis}/>
      <label>{t('partitionPositions')}<input name="positions" disabled={busy} value={cutText}
        onChange={(event) => setCuts(event.currentTarget.value)} placeholder="0.2; 0.7"/></label>
    </> : <>
      <Dropdown<Plane> field label={t('partitionPlane')} disabled={busy} value={plane}
        options={planes.map((value) => ({ value, label: value.toUpperCase() }))}
        onSelect={(next) => { setPlane(next); setValues({}); }}/>
      {kind === 'grid' && <div className="bound-fields">
        {field('count1', t('partitionCount') + ' ' + u.toUpperCase(), true)}
        {field('count2', t('partitionCount') + ' ' + v.toUpperCase(), true)}
      </div>}
      {kind !== 'grid' && <div className="bound-fields">
        {field('u0', t(kind === 'circle' ? 'partitionCenter' : 'partitionStart') + ' ' + u.toUpperCase())}
        {field('v0', t(kind === 'circle' ? 'partitionCenter' : 'partitionStart') + ' ' + v.toUpperCase())}
        {kind === 'line' && <>
          {field('u1', t('partitionEnd') + ' ' + u.toUpperCase())}
          {field('v1', t('partitionEnd') + ' ' + v.toUpperCase())}
        </>}
        {kind === 'circle' && field('radius', t('partitionRadius'))}
      </div>}
    </>}
    <label>{t('partitionNames')}<input name="names" disabled={busy} value={nameText}
      onChange={(event) => setNames(event.currentTarget.value)}/></label>
    <p className="muted">{t('partitionHint')}</p>
    {feedback?.key === key && (feedback.error ? <p className="inline-error" role="alert">{feedback.error}</p>
      : <div role="status">{feedback.result?.parts.map((part) => <p key={part.name}>
        {part.name} · {number.format(part.facets)} {t('partitionFacets')} · {t('partitionArea')} {number.format(part.area)}</p>)}
        {!!feedback.result?.crossing_facets && <p className="muted">{t('partitionApproximation')}</p>}</div>)}
    <footer className="form-footer">
      <button type="button" className="button" disabled={!valid || busy} onClick={() => void inspect()}>
        <SplitSquareHorizontal size={15}/> {t('partitionPreview')}
      </button>
      <button type="submit" className="button primary" disabled={!valid || busy}><Check size={16}/> {t('partitionApply')}</button>
    </footer>
  </form>;
}
