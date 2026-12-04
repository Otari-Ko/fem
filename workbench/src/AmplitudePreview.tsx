import type { Amplitude } from './api';
import { useLanguage } from './language';
import RunChart, { type PlotPoint } from './RunChart';

const turn = 2 * Math.PI;
const previewCycles = 24;
const sampleIntervals = 480;

function linearValue(points: PlotPoint[], time: number): number {
  const next = points.findIndex(([t]) => t >= time);
  if (next === 0) return points[0][1];
  if (next === -1) return points[points.length - 1][1];
  const [t0, v0] = points[next - 1];
  const [t1, v1] = points[next];
  if (time === t1) return v1;
  return v0 + (time - t0) / (t1 - t0) * (v1 - v0);
}

export function sampleAmplitude(curve: Amplitude, curves: Record<string, Amplitude>, end: number) {
  const times = new Set([0]);
  const resolving = new Set<Amplitude>();
  let shortestPeriod = Infinity;

  function resolve(law: Amplitude | undefined): ((t: number) => number) | undefined {
    if (!law || resolving.has(law)) return undefined;
    switch (law.type) {
      case 'constant': return () => law.value;
      case 'ramp':
      case 'table': {
        const points: PlotPoint[] = law.type === 'ramp' ? [[law.t0, law.v0], [law.t1, law.v1]] : law.points;
        if (!Array.isArray(points) || !points.length || points.some((p) => !Array.isArray(p) || p.length !== 2)) return undefined;
        for (const [t] of points) times.add(t);
        return (t) => linearValue(points, t);
      }
      case 'one_minus_cos':
        if (!(law.T > 0) || !Number.isFinite(law.T)) return undefined;
        shortestPeriod = Math.min(shortestPeriod, law.T);
        return (t) => {
          const offset = Math.abs(t % law.T);
          const phase = Math.min(offset, law.T - offset) / law.T;
          return 2 * Math.sin(Math.PI * phase) ** 2;
        };
      case 'sine':
        shortestPeriod = Math.min(shortestPeriod, turn / Math.abs(law.omega));
        return (t) => law.amp * Math.sin(law.omega * t + law.phase);
      case 'user': {
        if (!law.params) return undefined;
        const { p_min, p_max, T, t_ramp } = law.params;
        shortestPeriod = Math.min(shortestPeriod, T);
        times.add(t_ramp / 2);
        times.add(t_ramp);
        const mean = (p_max + p_min) / 2;
        const amplitude = (p_max - p_min) / 2;
        return (t) => {
          const weight = t < t_ramp ? (1 - Math.cos(Math.PI * t / t_ramp)) / 2 : 1;
          return weight * (mean + amplitude * Math.sin(turn * t / T));
        };
      }
      case 'sum': {
        if (!Array.isArray(law.curves) || law.curves.length < 2) return undefined;
        resolving.add(law);
        const terms = law.curves.map((name) => resolve(Object.hasOwn(curves, name) ? curves[name] : undefined));
        resolving.delete(law);
        if (!terms.every((term) => term !== undefined)) return undefined;
        return (t) => terms.reduce((total, term) => total + term(t), 0);
      }
    }
  }

  const evaluate = resolve(curve);
  const limit = Math.min(end, shortestPeriod * previewCycles);
  if (!evaluate || !(limit > 0)) return { points: [] };
  times.add(limit);
  if (Number.isFinite(shortestPeriod)) {
    for (let i = 1; i < sampleIntervals; i++) times.add(i / sampleIntervals * limit);
  }
  const points: PlotPoint[] = [...times].filter((t) => 0 <= t && t <= limit)
    .sort((a, b) => a - b).map((t) => [t, evaluate(t)]);
  return { points, shortened: limit < end };
}

export default function AmplitudePreview({ curve, curves, end }: {
  curve: Amplitude; curves: Record<string, Amplitude>; end: number;
}) {
  const { t } = useLanguage();
  const { points, shortened } = sampleAmplitude(curve, curves, end);
  const yLabel = t(curve.type === 'user' ? 'pressure' : 'curveMultiplier');
  const values = points.map((point) => point.every(Number.isFinite) ? point : null);
  const samples = values.filter((point) => point !== null).length;
  if (!samples) return <p className="curve-preview-empty" role="status">{t('curvePreviewUnavailable')}</p>;
  return <div className="curve-preview">
    <RunChart compact xLabel={t('curveTime')} yLabel={yLabel}
      series={[{ id: 0, title: yLabel, color: '#f3b86e', dash: [], points: values, samples, missing: values.length - samples }]}/>
    {shortened && <p className="muted">{t('curvePreviewShortened')}</p>}
  </div>;
}
