import { useLayoutEffect, useMemo, useRef, useState } from 'react';
import { useLanguage } from './language';

export type PlotPoint = [number, number];
export type PlotSeries = { points: (PlotPoint | null)[]; samples: number; missing: number; peak?: PlotPoint };
export type ChartSeries = PlotSeries & { id: number; title: string; color: string; dash: number[] };

const margins = { top: 16, right: 14, bottom: 37, left: 67 };

function axis(minimum: number, maximum: number, count: number) {
  const magnitude = Math.max(Math.abs(minimum), Math.abs(maximum));
  const scale = magnitude ? 10 ** Math.floor(Math.log10(magnitude)) || magnitude : 1;
  const min = minimum / scale, max = maximum / scale;
  const padding = min === max ? 0.1 : 0;
  const spacing = (max - min + 2 * padding) / count || 1;
  const power = 10 ** Math.floor(Math.log10(spacing));
  const unit = [1, 2, 2.5, 5, 10].find((factor) => factor * power >= spacing)! * power;
  const start = Math.floor((min - padding) / unit);
  const end = Math.ceil((max + padding) / unit);
  const fractions = Array.from({ length: end - start + 1 }, (_, index) => (start + index) * unit);
  return {
    ticks: fractions.map((fraction) => fraction * scale).filter(Number.isFinite),
    fraction: (value: number) => (value / scale / unit - start) / (end - start),
  };
}

export default function RunChart({ series, xLabel, yLabel, compact = false }: {
  series: ChartSeries[]; xLabel: string; yLabel: string; compact?: boolean;
}) {
  const { t, dateLocale } = useLanguage();
  const canvas = useRef<HTMLCanvasElement>(null);
  const [size, setSize] = useState({ width: 0, height: 0, ratio: 1 });
  const [active, setActive] = useState<{ curve: number; index: number }>();
  const formatter = useMemo(() => new Intl.NumberFormat(dateLocale, { maximumSignificantDigits: 7 }), [dateLocale]);
  const scientific = useMemo(() => new Intl.NumberFormat(dateLocale, {
    notation: 'scientific', maximumSignificantDigits: 5,
  }), [dateLocale]);
  const format = (value: number) => (value !== 0 && (Math.abs(value) < 0.001 || Math.abs(value) >= 1e5)
    ? scientific : formatter).format(value);
  const { width, height, ratio } = size;
  const innerWidth = Math.max(1, width - margins.left - margins.right);
  const innerHeight = Math.max(1, height - margins.top - margins.bottom);
  const values = useMemo(() => series.map((line) => line.points.filter((point): point is PlotPoint => point !== null)), [series]);
  const bounds = useMemo(() => {
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    for (const curve of values) {
      for (const [x, y] of curve) {
        minX = Math.min(minX, x); maxX = Math.max(maxX, x);
        minY = Math.min(minY, y); maxY = Math.max(maxY, y);
      }
    }
    return { minX, maxX, minY, maxY };
  }, [values]);
  const x = axis(bounds.minX, bounds.maxX, innerWidth > 420 ? 6 : 4);
  const y = axis(bounds.minY, bounds.maxY, 5);
  const atX = (value: number) => margins.left + x.fraction(value) * innerWidth;
  const atY = (value: number) => margins.top + (1 - y.fraction(value)) * innerHeight;
  const bottom = margins.top + innerHeight;
  const selected = active && values[active.curve]?.[active.index];

  useLayoutEffect(() => {
    const element = canvas.current;
    if (!element) return;
    const measure = () => {
      const { width, height } = element.getBoundingClientRect();
      setSize({ width, height, ratio: Math.min(3, window.devicePixelRatio || 1) });
    };
    const observer = new ResizeObserver(measure);
    observer.observe(element);
    measure();
    return () => observer.disconnect();
  }, []);

  useLayoutEffect(() => {
    const context = canvas.current?.getContext('2d');
    if (!context || !width || !height) return;
    context.setTransform(ratio, 0, 0, ratio, 0, 0);
    context.clearRect(0, 0, width, height);
    context.lineWidth = 1;
    context.font = '11px ui-monospace, monospace';
    context.textBaseline = 'middle';
    context.strokeStyle = '#2c3d49';
    context.fillStyle = '#a0b0bc';
    context.textAlign = 'right';
    for (const tick of y.ticks) {
      const position = atY(tick);
      context.beginPath();
      context.moveTo(margins.left, position);
      context.lineTo(width - margins.right, position);
      context.stroke();
      context.fillText(format(tick), margins.left - 7, position, margins.left - 10);
    }
    context.textAlign = 'center';
    for (const tick of x.ticks) {
      const position = atX(tick);
      context.beginPath();
      context.moveTo(position, margins.top);
      context.lineTo(position, bottom);
      context.stroke();
      context.fillText(format(tick), Math.max(18, Math.min(width - 18, position)), bottom + 12);
    }
    context.strokeStyle = '#627887';
    context.beginPath();
    context.moveTo(margins.left, margins.top);
    context.lineTo(margins.left, bottom);
    context.lineTo(width - margins.right, bottom);
    context.stroke();
    context.font = '12px system-ui, sans-serif';
    context.fillText(xLabel, margins.left + innerWidth / 2, height - 8, innerWidth);

    for (const line of series) {
      context.strokeStyle = line.color;
      context.fillStyle = line.color;
      context.lineWidth = 2;
      context.setLineDash(line.dash);
      context.beginPath();
      let previous: PlotPoint | null = null;
      for (const point of line.points) {
        if (point) {
          if (previous) context.lineTo(atX(point[0]), atY(point[1]));
          else context.moveTo(atX(point[0]), atY(point[1]));
        }
        previous = point;
      }
      context.stroke();
      line.points.forEach((point, index) => {
        if (point && !line.points[index - 1] && !line.points[index + 1]) {
          context.beginPath();
          context.arc(atX(point[0]), atY(point[1]), 2.5, 0, Math.PI * 2);
          context.fill();
        }
      });
    }
    context.setLineDash([]);
    if (selected && active) {
      const [xValue, yValue] = selected;
      context.strokeStyle = '#8fa6b6';
      context.lineWidth = 1;
      context.setLineDash([3, 4]);
      context.beginPath();
      context.moveTo(atX(xValue), margins.top);
      context.lineTo(atX(xValue), bottom);
      context.stroke();
      context.setLineDash([]);
      context.fillStyle = series[active.curve].color;
      context.beginPath();
      context.arc(atX(xValue), atY(yValue), 4, 0, Math.PI * 2);
      context.fill();
    }
  });

  return <figure className={compact ? 'run-chart compact-chart' : 'run-chart'}>
    <div className="chart-caption">{yLabel}</div>
    <canvas ref={canvas} width={Math.round(width * ratio)} height={Math.round(height * ratio)}
      aria-label={`${yLabel} · ${xLabel}`} tabIndex={0}
      onPointerLeave={() => setActive(undefined)} onBlur={() => setActive(undefined)}
      onPointerMove={(event) => {
        const bounds = event.currentTarget.getBoundingClientRect();
        const px = event.clientX - bounds.left, py = event.clientY - bounds.top;
        if (px < margins.left || px > width - margins.right || py < margins.top || py > bottom) {
          setActive(undefined);
          return;
        }
        let nearest: { curve: number; index: number } | undefined;
        let distance = Infinity;
        values.forEach((curve, i) => curve.forEach(([xValue, yValue], index) => {
          const error = (atX(xValue) - px) ** 2 + (atY(yValue) - py) ** 2;
          if (error < distance) {
            distance = error;
            nearest = { curve: i, index };
          }
        }));
        setActive(nearest);
      }}
      onKeyDown={(event) => {
        if (!['ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown'].includes(event.key)) return;
        event.preventDefault();
        const curve = active?.curve ?? 0;
        const nextCurve = event.key === 'ArrowUp' ? (curve + values.length - 1) % values.length
          : event.key === 'ArrowDown' ? (curve + 1) % values.length : curve;
        const offset = event.key === 'ArrowLeft' ? -1 : event.key === 'ArrowRight' ? 1 : 0;
        const index = Math.max(0, Math.min(values[nextCurve].length - 1, (active ? active.index + offset : 0)));
        setActive({ curve: nextCurve, index });
      }}/>
    <figcaption className="chart-reading" aria-live="polite">
      {selected && active ? <>{!compact && <span>{series[active.curve].title}</span>}
        <span className="mono">{xLabel} = {format(selected[0])} · {compact ? yLabel : 'Y'} = {format(selected[1])}</span></>
        : <span className="muted">{t('chartReadPoint')}</span>}
    </figcaption>
    {!compact && <ul className="chart-legend">
      {series.map((line) => <li key={line.id}>
        <span className="chart-swatch" style={{ color: line.color, borderTopStyle: line.dash.length ? 'dashed' : 'solid' }}/>
        <span className="chart-series-name">{line.title}</span>
        {line.peak && <span className="mono chart-peak" title={t('chartAbsolutePeak')}>{t('chartPeak')} {format(line.peak[1])}</span>}
      </li>)}
    </ul>}
  </figure>;
}
