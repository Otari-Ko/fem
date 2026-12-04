import { useRef, useState, type FormEvent } from 'react';
import { Check, Plus, Trash2 } from 'lucide-react';
import type { Amplitude } from './api';
import AmplitudePreview from './AmplitudePreview';
import { dependsOn } from './curveEditing';
import Dropdown from './Dropdown';
import { useLanguage, type Message } from './language';
import { ParameterField, ParameterLabel } from './ParameterHelp';

const TYPES = ['ramp', 'one_minus_cos', 'sine', 'table', 'constant', 'user', 'sum'] as const;
const FIELDS = {
  ramp: [['t0', 'curveStartTime', 'curveT0'], ['t1', 'curveEndTime', 'curveT1'],
    ['v0', 'curveStartValue', 'curveV0'], ['v1', 'curveEndValue', 'curveV1']],
  one_minus_cos: [['period', 'curvePeriod', 'curveCosinePeriod']],
  sine: [['period', 'curvePeriod', 'curvePeriod'], ['phase', 'curvePhase', 'curvePhase'],
    ['amp', 'curveMultiplier', 'curveSineAmplitude']],
  constant: [['factor', 'curveMultiplier', 'curveConstant']],
  user: [['p_min', 'curveMinPressure', 'curvePressureMin'], ['p_max', 'curveMaxPressure', 'curvePressureMax'],
    ['period', 'curvePeriod', 'curvePeriod'], ['t_ramp', 'curveRiseTime', 'curveRiseTime']],
  table: [],
  sum: [],
} as const;

export default function AmplitudeEditor({ curves, duration, busy, initial, onSave }: {
  curves: Record<string, Amplitude>; duration: unknown; busy: boolean; initial?: { name: string; curve: Amplitude };
  onSave: (name: string, curve: Amplitude) => Promise<void>;
}) {
  const { t, curveType, curveName } = useLanguage();
  const end = typeof duration === 'number' && duration > 0 && Number.isFinite(duration) ? duration : 1;
  const saved = initial?.curve;
  const [kind, setKind] = useState<Amplitude['type']>(saved?.type ?? 'ramp');
  const [terms, setTerms] = useState<string[]>(saved?.type === 'sum' ? saved.curves : []);
  const termOptions = Object.keys(curves).filter((name) => !initial || !dependsOn(curves, name, initial.name));
  const originalSine = saved?.type === 'sine' ? saved : undefined;
  const directFrequency = originalSine !== undefined && originalSine.omega <= 0;
  const originalPeriod = originalSine ? String(directFrequency ? originalSine.omega : (2 * Math.PI) / originalSine.omega) : undefined;
  const [values, setValues] = useState(() => ({
    t0: String(saved?.type === 'ramp' ? saved.t0 : 0), t1: String(saved?.type === 'ramp' ? saved.t1 : end),
    v0: String(saved?.type === 'ramp' ? saved.v0 : 0), v1: String(saved?.type === 'ramp' ? saved.v1 : 1),
    factor: String(saved?.type === 'constant' ? saved.value : 1),
    period: originalPeriod ?? String(saved?.type === 'one_minus_cos' ? saved.T : saved?.type === 'user' ? saved.params.T : end),
    phase: String(originalSine?.phase ?? 0), amp: String(originalSine?.amp ?? 1),
    p_min: String(saved?.type === 'user' ? saved.params.p_min : 0),
    p_max: String(saved?.type === 'user' ? saved.params.p_max : 1),
    t_ramp: String(saved?.type === 'user' ? saved.params.t_ramp : end / 5),
  }));
  const [points, setPoints] = useState(() => (saved?.type === 'table' ? saved.points : [[0, 0], [end, 1]])
    .map(([time, value], id) => ({ id, time: String(time), value: String(value) })));
  const nextId = useRef(points.length);
  const pointList = useRef<HTMLDivElement>(null);
  const [error, setError] = useState('');

  function changePoint(id: number, field: 'time' | 'value', value: string) {
    setPoints((previous) => previous.map((point) => point.id === id ? { ...point, [field]: value } : point));
    setError('');
  }

  function readCurve(): Amplitude | Message {
    const number = (field: keyof typeof values) => Number(values[field]);
    if (FIELDS[kind].some(([field]) => values[field] === '' || !Number.isFinite(number(field)))) {
      return 'curveFiniteValues';
    }
    switch (kind) {
      case 'constant':
        return { type: kind, value: number('factor') };
      case 'sum': {
        const selected = terms.filter((term) => termOptions.includes(term));
        if (selected.length < 2) return 'curveSumNeedsTerms';
        return { type: kind, curves: selected };
      }
      case 'ramp':
        if (number('t0') >= number('t1')) return 'curveIncreasingTime';
        return { type: kind, t0: number('t0'), t1: number('t1'), v0: number('v0'), v1: number('v1') };
      case 'one_minus_cos':
        if (number('period') <= 0) return 'curvePositivePeriod';
        return { type: kind, T: number('period') };
      case 'sine': {
        const omega = originalSine && values.period === originalPeriod ? originalSine.omega
          : directFrequency ? number('period') : (2 * Math.PI) / number('period');
        if (!directFrequency && number('period') <= 0 || !Number.isFinite(omega)) {
          return 'curvePositivePeriod';
        }
        return { type: kind, omega, phase: number('phase'), amp: number('amp') };
      }
      case 'table': {
        const rows: [number, number][] = points.map(({ time, value }) => [Number(time), Number(value)]);
        if (!rows.length || points.some(({ time, value }) => time === '' || value === '') || rows.some((row) => row.some((value) => !Number.isFinite(value)))) {
          return 'curveFiniteValues';
        }
        if (rows.some(([time], index) => index > 0 && time <= rows[index - 1][0])) {
          return 'curveIncreasingTime';
        }
        return { type: kind, points: rows };
      }
      case 'user':
        if (number('period') <= 0 || number('t_ramp') < 0 || number('p_min') > number('p_max')) {
          return 'curvePulseRange';
        }
        return { type: kind, params: { ...(saved?.type === 'user' ? saved.params : {}),
          p_min: number('p_min'), p_max: number('p_max'), T: number('period'), t_ramp: number('t_ramp') } };
    }
  }

  const curve = readCurve();
  function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    if (busy || typeof curve === 'string') return;
    const name = String(new FormData(event.currentTarget).get('curveName') ?? '');
    const key = name === initial?.name ? name : name.trim();
    if (!key || key !== initial?.name && Object.hasOwn(curves, key)) {
      setError(t(key ? 'curveNameTaken' : 'curveNameRequired'));
      return;
    }
    setError('');
    void onSave(key, saved?.type === curve.type ? { ...saved, ...curve } as Amplitude : curve);
  }

  return <form className="form-stack amplitude-editor" onSubmit={submit}>
    <div className="amplitude-editor-grid">
      <div className="form-stack">
        <ParameterField label={t('curveName')} topic="curveName">
          <input data-initial-focus name="curveName" required defaultValue={initial?.name ?? ''}
            disabled={busy} onChange={() => { if (error) setError(''); }}/>
        </ParameterField>
        <Dropdown<Amplitude['type']> field label={t('curveType')} help="curveType" value={kind} disabled={busy}
          options={TYPES.map((value) => ({ value, label: curveType(value) }))}
          onSelect={(value) => { setKind(value); setError(''); }}/>
        {kind === 'sum' ? <Dropdown field label={t('curveTerms')} values={terms} disabled={busy}
          options={termOptions.map((value) => ({ value, label: curveName(value, curves[value]?.type) }))}
          onToggle={(value) => setTerms((current) => current.includes(value)
            ? current.filter((term) => term !== value) : [...current, value])}/>
        : kind === 'table' ? <div className="form-stack">
          <div className="curve-table-scroll" ref={pointList} tabIndex={0} role="region" aria-label={t('curveTable')}>
            <table className="curve-table">
              <thead><tr><th scope="col"><ParameterLabel label={t('curveTime')} topic="curveTableTime"/></th>
                <th scope="col"><ParameterLabel label={t('curveMultiplier')} topic="curveTableValue"/></th><th/></tr></thead>
              <tbody>{points.map((point, index) => <tr key={point.id}>
                <td><input type="number" step="any" required disabled={busy} aria-label={`${t('curveTime')} ${index + 1}`}
                  value={point.time} onChange={(event) => changePoint(point.id, 'time', event.currentTarget.value)}/></td>
                <td><input type="number" step="any" required disabled={busy} aria-label={`${t('curveMultiplier')} ${index + 1}`}
                  value={point.value} onChange={(event) => changePoint(point.id, 'value', event.currentTarget.value)}/></td>
                <td><button className="icon-btn subtle" type="button" disabled={busy || points.length === 1}
                  aria-label={`${t('curveRemovePoint')} ${index + 1}`} onClick={() => {
                    setPoints((previous) => previous.filter(({ id }) => id !== point.id));
                    setError('');
                  }}><Trash2 size={15}/></button></td>
              </tr>)}</tbody>
            </table>
          </div>
          <button className="button compact" type="button" disabled={busy} onClick={() => {
            const id = nextId.current++;
            setPoints((previous) => [...previous, { id, time: '', value: '' }]);
            setError('');
            requestAnimationFrame(() => pointList.current?.querySelector<HTMLInputElement>('tr:last-child input')?.focus());
          }}><Plus size={15}/> {t('curveAddPoint')}</button>
        </div> : <div className="bound-fields">
          {FIELDS[kind].map(([field, label, topic]) => {
            const frequency = kind === 'sine' && field === 'period' && directFrequency;
            return <ParameterField key={field} label={t(frequency ? 'curveOmega' : label)} topic={frequency ? 'curveOmega' : topic}>
              <input type="number" step="any" required disabled={busy} value={values[field]} onChange={(event) => {
                const value = event.currentTarget.value;
                setValues((previous) => ({ ...previous, [field]: value }));
                setError('');
              }}/>
            </ParameterField>;
          })}
        </div>}
        <p className="muted">{t(kind === 'user' ? 'curvePulseHint' : 'curveMultiplierHint')}
          {kind === 'one_minus_cos' && ` ${t('curveCosineHint')}`}
          {kind === 'table' && ` ${t('curveTableHint')}`}</p>
        {error && <p className="inline-error" role="alert">{error}</p>}
      </div>
      {typeof curve === 'string'
        ? <p className="curve-preview-empty" role="status">{t(curve)}</p>
        : <AmplitudePreview curve={curve} curves={curves} end={end}/>}
    </div>
    <footer className="form-footer"><button className="button primary" disabled={busy || typeof curve === 'string'}><Check size={16}/> {t('save')}</button></footer>
  </form>;
}
