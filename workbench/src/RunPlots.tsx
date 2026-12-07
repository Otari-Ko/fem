import { useEffect, useState } from 'react';
import { LoaderCircle, Plus, X } from 'lucide-react';
import { api, type Run } from './api';
import Dropdown from './Dropdown';
import RunChart, { type ChartSeries, type PlotSeries } from './RunChart';
import { useLanguage } from './language';

type Source = 'probes' | 'fields';
type Statistic = 'mean' | 'minimum' | 'maximum';
type Field = { name: string; location: string; components: number };
type Options = { columns?: string[]; default_column?: string | null; fields?: Field[] };
type Value = { key: string; label: string; value: string; component?: number };
type Curve = { id: number; runId: string; selected?: string };
const colors = ['#f3b86e', '#81c9ed', '#9cdaac', '#d2bbf7', '#f4a1a1', '#9fddda'];
const dashes = [[], [7, 4], [2, 4], [10, 4, 2, 4], [5, 3], [3, 5]];
const voigt = ['₁₁', '₂₂', '₃₃', '₁₂', '₂₃', '₁₃'];
const axes = ['X', 'Y', 'Z'];
const supports = (run: Run, source: Source) => run.state === 'succeeded'
  && (source === 'probes' ? Boolean(run.csv_path) : Boolean(run.pvd_path));

function usePlotRequests<T>(action: string, args: Record<string, unknown>[]) {
  const key = JSON.stringify(args);
  const [result, setResult] = useState<{ key: string; replies: PromiseSettledResult<T>[] }>();
  useEffect(() => {
    let active = true;
    const requests: Record<string, unknown>[] = JSON.parse(key);
    if (requests.length) {
      void Promise.allSettled(requests.map((request) => api<T>(action, request))).then((replies) => {
        if (active) setResult({ key, replies });
      });
    }
    return () => { active = false; };
  }, [action, key]);
  return key === '[]' ? [] : result?.key === key ? result.replies : undefined;
}

function usePlotLabels() {
  const { t } = useLanguage();
  const labels: Record<string, string> = {
    CauchyMises: t('outputMises'),
    MeanOdqvist: t('outputSlip'),
    Displacement: t('displacement'),
    Velocity: t('chartVelocity'),
    t: t('chartTime'),
    step: t('chartStep'),
  };
  const label = (name: string) => Object.hasOwn(labels, name) ? labels[name] : name;
  const choices = (options?: Options): Value[] => {
    if (options?.columns) {
      return options.columns.filter((name) => name !== 't' && name !== 'step')
        .map((name) => ({ key: name, label: name, value: name }));
    }
    return (options?.fields ?? []).flatMap(({ name, components }) => {
      if (name === 'region_id') return [];
      if (components === 1) return [{ key: name, label: label(name), value: name }];
      const entries: Value[] = Array.from({ length: components }, (_, component) => ({
        key: `${name}/${component}`,
        label: name === 'CauchyStress' && voigt[component] ? `σ${voigt[component]} (${t('chartCauchy')})`
          : `${label(name)} · ${axes[component] ?? component + 1}`,
        value: name, component,
      }));
      if (name === 'Displacement' || name === 'Velocity') {
        entries.push({ key: name, label: `${label(name)} · ${t('chartMagnitude')}`, value: name });
      }
      return entries;
    });
  };
  return { label, choices };
}

export default function RunPlots({ project, run, runs }: { project: string; run: Run; runs: Run[] }) {
  const { t } = useLanguage();
  const [source, setSource] = useState<Source>(() => run.csv_path ? 'probes' : 'fields');
  const hasCsv = supports(run, 'probes'), hasVtu = supports(run, 'fields');
  if (!hasCsv && !hasVtu) {
    return <p className="plot-message muted" role="status">{t(run.state === 'running' ? 'chartWaitForRun' : 'chartNoResults')}</p>;
  }
  const active = source === 'probes' && hasCsv || source === 'fields' && hasVtu ? source : hasCsv ? 'probes' : 'fields';
  return <section className="run-plots" aria-label={t('runCharts')}>
    <Dropdown<Source> field label={t('chartSource')} value={active} onSelect={setSource}
      options={[
        ...(hasCsv ? [{ value: 'probes' as const, label: t('chartCsv') }] : []),
        ...(hasVtu ? [{ value: 'fields' as const, label: t('chartFields') }] : []),
      ]}/>
    <PlotCurves key={active} project={project} run={run} runs={runs} source={active}/>
  </section>;
}

function PlotCurves({ project, run, runs, source }: { project: string; run: Run; runs: Run[]; source: Source }) {
  const { t, dateLocale, number } = useLanguage();
  const { label, choices } = usePlotLabels();
  const [curves, setCurves] = useState<Curve[]>([{ id: 0, runId: run.run_id }]);
  const [nextId, setNextId] = useState(1);
  const [selectedX, setX] = useState('t');
  const [statistic, setStatistic] = useState<Statistic>('mean');
  const availableRuns = runs.filter((item) => supports(item, source) || curves.some((curve) => curve.runId === item.run_id));
  const ids = [...new Set(curves.map((curve) => curve.runId))];
  const catalogs = usePlotRequests<Options>('run_plot_options', ids.map((run_id) => ({ project, run_id, source })));
  const catalogsByRun = new Map(ids.map((id, index) => [id, catalogs?.[index]]));
  const firstCatalog = catalogsByRun.get(run.run_id);
  const columns = firstCatalog?.status === 'fulfilled' ? firstCatalog.value.columns ?? [] : [];
  const x = columns.includes(selectedX) ? selectedX : 't';
  const entries = curves.map((curve) => {
    const response = catalogsByRun.get(curve.runId);
    const options = response?.status === 'fulfilled' ? response.value : undefined;
    const measures = choices(options);
    const preferred = options?.default_column ?? (source === 'fields' ? 'CauchyStress/3' : undefined);
    const chosen = measures.find((item) => item.key === curve.selected)
      ?? measures.find((item) => item.key === preferred) ?? measures[0];
    const runLabel = availableRuns.find((item) => item.run_id === curve.runId)?.grain_configuration?.name ?? curve.runId.slice(0, 10);
    return { ...curve, response, measures, chosen, runLabel };
  });
  const activeEntries = entries.filter((entry) => entry.chosen);
  const replies = usePlotRequests<PlotSeries>('run_plot_series', activeEntries.map((entry) => ({
    project, run_id: entry.runId, source, value: entry.chosen!.value,
    component: entry.chosen!.component, x_column: x, statistic,
  })));
  const seriesById = new Map(activeEntries.map((entry, index) => [entry.id, replies?.[index]]));
  const visible: ChartSeries[] = [];
  const visibleLabels = new Set<string>();
  entries.forEach((entry, index) => {
    const reply = seriesById.get(entry.id);
    if (reply?.status !== 'fulfilled' || !reply.value.samples || !entry.chosen) return;
    visibleLabels.add(entry.chosen.label);
    visible.push({ ...reply.value, id: entry.id, title: `${entry.chosen.label} · ${entry.runLabel}`,
      color: colors[index], dash: dashes[index] });
  });
  const runOptions = availableRuns.map((item) => ({
    value: item.run_id, label: item.modified_at
      ? `${item.grain_configuration?.name ?? item.run_id.slice(0, 10)} · ${new Date(item.modified_at * 1000).toLocaleString(dateLocale)}`
      : item.grain_configuration?.name ?? item.run_id.slice(0, 10),
  }));
  const replace = (id: number, patch: Partial<Curve>) => setCurves((items) => items.map((item) =>
    item.id === id ? { ...item, ...patch } : item));
  const statOptions = [
    { value: 'mean', label: t('chartMean') },
    { value: 'minimum', label: t('chartMinimum') },
    { value: 'maximum', label: t('chartMaximum') },
  ] as const;
  const yLabel = visibleLabels.size === 1 ? [...visibleLabels][0] : t('chartValue');
  return <>
    <div className="plot-selectors">
      {source === 'probes' ? <Dropdown field label={t('chartXAxis')} value={x} onSelect={setX}
        options={columns.map((value) => ({ value, label: label(value) }))}/>
        : <Dropdown<Statistic> field label={t('chartStatistic')} value={statistic} onSelect={setStatistic}
            options={[...statOptions]}/>}
    </div>
    <div className="plot-curves">
      {entries.map((entry, index) => {
        const reply = seriesById.get(entry.id);
        const error = entry.response?.status === 'rejected' ? entry.response.reason
          : reply?.status === 'rejected' ? reply.reason : undefined;
        return <div key={entry.id} className="plot-curve" style={{ borderLeftColor: colors[index] }}>
          <div className="plot-curve-row">
            {index === 0 ? <label>{t('chartRun')}<output className="plot-run mono">{entry.runLabel}</output></label>
              : <Dropdown field label={t('chartRun')} value={entry.runId} options={runOptions}
                  onSelect={(runId) => replace(entry.id, { runId })}/>}
            <Dropdown field label={t(source === 'fields' ? 'chartField' : 'chartYAxis')} value={entry.chosen?.key ?? ''}
              options={entry.measures.map((item) => ({ value: item.key, label: item.label }))}
              onSelect={(selected) => replace(entry.id, { selected })}/>
            {index > 0 && <button className="icon-btn subtle" type="button" aria-label={t('chartRemoveCurve')}
              title={t('chartRemoveCurve')} onClick={() => setCurves((items) => items.filter((item) => item.id !== entry.id))}>
              <X size={15}/>
            </button>}
          </div>
          {error !== undefined && <p className="inline-error" role="status">{String(error)}</p>}
          {entry.response?.status === 'fulfilled' && !entry.chosen && <p className="muted">{t('chartNoValues')}</p>}
          {reply?.status === 'fulfilled' && reply.value.missing > 0 && <p className="muted">{t('chartMissing')} {number.format(reply.value.missing)}</p>}
          {reply?.status === 'fulfilled' && !reply.value.samples && <p className="muted">{t('chartNoSamples')}</p>}
        </div>;
      })}
      <button className="button compact plot-add" type="button" disabled={curves.length >= colors.length || !activeEntries.length} onClick={() => {
        const used = new Set(curves.map((item) => item.runId));
        const other = availableRuns.find((item) => !used.has(item.run_id));
        const primary = entries[0];
        const alternate = primary.measures.find((item) => !entries.some((entry) => entry.runId === primary.runId && entry.chosen?.key === item.key));
        setCurves([...curves, { id: nextId, runId: other?.run_id ?? primary.runId,
          selected: (other ? primary.chosen : alternate)?.key }]);
        setNextId(nextId + 1);
      }}><Plus size={15}/> {t('chartAddCurve')}</button>
    </div>
    {visible.length > 0 && <RunChart series={visible} xLabel={label(x)}
      yLabel={source === 'fields' ? `${yLabel} · ${statOptions.find(({ value }) => value === statistic)!.label}` : yLabel}/>}
    {(!catalogs || !replies) && <p className="plot-message muted" role="status"><LoaderCircle size={14} className="spin"/> {t('chartLoading')}</p>}
  </>;
}
