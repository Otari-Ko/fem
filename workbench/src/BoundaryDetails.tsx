import { useEffect, useMemo, useRef } from 'react';
import type { Amplitude, Axis, Boundary } from './api';
import { sampleAmplitude } from './AmplitudePreview';
import { useLanguage } from './language';

const axisColors = { x: '#86e8fa', y: '#ffc981', z: '#c7aaff' };
const unitAmplitude: Amplitude = { type: 'constant', value: 1 };

export default function BoundaryDetails({ id, condition, axes, curves, endTime, unit }: {
  id: string; condition: Boundary; axes: readonly Axis[]; curves: Record<string, Amplitude>; endTime: unknown; unit: string;
}) {
  const { t, dateLocale, curveName } = useLanguage();
  const number = useMemo(() => new Intl.NumberFormat(dateLocale, { maximumSignificantDigits: 7 }), [dateLocale]);
  const canvas = useRef<HTMLCanvasElement>(null);
  const isPressure = condition.kind === 'pressure';
  const base = condition.value ?? 0;
  const components = axes.map((axis, i) => ({
    axis: axis.toUpperCase(), color: axisColors[axis],
    value: condition.fix?.includes(axis) ? (Array.isArray(base) ? base[i] : base) : undefined,
  }));
  const series = isPressure ? [{ value: typeof base === 'number' ? base : undefined, color: '#ff9dd9' }] : components;
  const profile = condition.coordinate_scale;
  const origin = profile?.origin ?? 0;
  const end = typeof endTime === 'number' && Number.isFinite(endTime) && endTime > 0 ? endTime : 0;
  const curve = condition.amplitude
    ? (Object.hasOwn(curves, condition.amplitude) ? curves[condition.amplitude] : undefined)
    : unitAmplitude;
  const plot = useMemo(() => curve && end ? sampleAmplitude(curve, curves, end) : undefined, [curve, curves, end]);
  const plotEnd = plot?.points.at(-1)?.[0];
  const canPlot = !!plotEnd && !!plot?.points.some(([, factor]) =>
    series.some(({ value }) => value !== undefined && Number.isFinite(value * factor)));
  const plotLabel = t(profile ? 'boundaryProfileLoadPreview' : 'boundaryLoadPreview');

  useEffect(() => {
    const element = canvas.current;
    const ctx = element?.getContext('2d');
    if (!element || !ctx || !plot || !plotEnd) return;
    const { width, height } = element;
    const padding = 6;
    let low = 0, high = 0;
    const traces = series.flatMap(({ value, color }) => value === undefined ? []
      : [{ color, points: plot.points.map(([time, factor]) => ({ time, value: factor * value })) }]);
    for (const { points } of traces) {
      for (const { value } of points) {
        if (!Number.isFinite(value)) continue;
        low = Math.min(low, value);
        high = Math.max(high, value);
      }
    }
    const magnitude = Math.max(Math.abs(low), high);
    const y = (value: number) => magnitude
      ? padding + (height - 2 * padding) * ((high / magnitude - value / magnitude) / (high / magnitude - low / magnitude))
      : height / 2;
    ctx.clearRect(0, 0, width, height);
    ctx.strokeStyle = '#435863';
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(padding, y(0));
    ctx.lineTo(width - padding, y(0));
    ctx.stroke();
    ctx.lineCap = 'round';
    ctx.lineJoin = 'round';
    ctx.lineWidth = 3;
    for (const { color, points } of traces) {
      ctx.strokeStyle = color;
      ctx.beginPath();
      let started = false;
      for (const { time, value } of points) {
        if (!Number.isFinite(value)) {
          started = false;
          continue;
        }
        const x = padding + (width - 2 * padding) * (time / plotEnd);
        if (started) ctx.lineTo(x, y(value));
        else ctx.moveTo(x, y(value));
        started = true;
      }
      ctx.stroke();
    }
  }, [plot, plotEnd, series]);

  return <div id={id} className="boundary-summary">
    {condition.kind === 'periodic' ? <div>{t('periodicGradient')}
      {condition.H?.map((row, i) => <div key={i}>{row.map((v) => number.format(v)).join('　')}</div>)}
      {condition.tolerance !== undefined && <div>{t('periodicTolerance')} {number.format(condition.tolerance)}</div>}
      <div>{t('amplitude')} · {condition.amplitude}</div>
    </div> : isPressure ? <div>{t(condition.amplitude ? 'boundaryBasePressure' : 'pressure')} <strong>{typeof base === 'number' ? number.format(base) : '—'}</strong></div>
      : <div>
        <div>{t(condition.amplitude || profile ? 'boundaryBaseDisplacement' : 'displacement')} <span className="muted">({unit})</span></div>
        <ul className="boundary-summary-values">{components.map(({ axis, value, color }) => <li key={axis}>
          {value !== undefined && <span className="boundary-series-mark" aria-hidden="true" style={{ backgroundColor: color }}/>}
          <strong>{axis}</strong> {value === undefined ? <span className="muted">{t('boundaryFreeAxis')}</span> : `= ${number.format(value)}`}
        </li>)}</ul>
      </div>}
    {profile && <p className="muted">{t('boundaryProfileRange')} {profile.axis.toUpperCase()} {number.format(origin)} → {number.format(origin + profile.length)} {unit}</p>}
    {canPlot && plotEnd !== undefined ? <figure className="boundary-thumbnail">
      <canvas ref={canvas} width={384} height={88} role="img" aria-label={plotLabel}/>
      <figcaption>
        <span title={condition.amplitude || undefined}>{condition.amplitude ? curveName(condition.amplitude, curve?.type) : t('constant')}</span>
        <span>t 0 → {number.format(plotEnd)}</span>
      </figcaption>
      {(profile || plot?.shortened) && <p className="muted">{profile && plotLabel}{profile && plot?.shortened && ' · '}
        {plot?.shortened && t('curvePreviewShortened')}</p>}
    </figure> : <p className="muted">{t('curvePreviewUnavailable')}</p>}
  </div>;
}
