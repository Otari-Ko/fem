import { useEffect, useState } from 'react';
import { api, type Project, type Point } from './api';
import { useLanguage } from './language';
import type { Action } from './Panels';

type SeamReport = {
  axes: { axis: string; nodes: number; facets: number; max_gap: number }[];
  nonuniform_grains: string[]; moved_nodes: number; tolerance: number; revision: number;
};
type Texture = { revision: number; degrees: Record<string, Point | null> };

export default function PeriodicRve({ project, perform, disabled }: { project: Project; perform: Action; disabled: boolean }) {
  const { t } = useLanguage();
  const [texture, setTexture] = useState(false);
  return <div className="rve">
    <div className="rve-switch" role="group" aria-label={t('periodicRve')}>
      <button className="button" aria-pressed={!texture} onClick={() => setTexture(false)}>{t('rveSeams')}</button>
      <button className="button" aria-pressed={texture} onClick={() => setTexture(true)}>{t('rveOrientation')}</button>
    </div>
    {texture ? <GrainTexture key={project.revision} project={project} perform={perform} disabled={disabled}/>
      : <Seams key={project.mesh} project={project} perform={perform} disabled={disabled}/>}
  </div>;
}

type Props = { project: Project; perform: Action; disabled: boolean };

function Seams({ project, perform, disabled }: Props) {
  const { t, number } = useLanguage();
  const periodic = project.case?.boundary_conditions.boundary.find(item => item.kind === 'periodic');
  const bounds = project.summary?.bounds;
  const defaultTolerance = bounds && 1e-8 * Math.max(...[0, 1, 2].map(a => bounds[a + 3] - bounds[a]));
  const [tol, setTol] = useState(String(periodic?.tolerance ?? defaultTolerance ?? ''));
  const [result, setResult] = useState<SeamReport>();
  const [error, setError] = useState('');
  const [checking, setChecking] = useState(false);
  async function check() {
    setChecking(true); setError(''); setResult(undefined);
    try {
      setResult(await api<SeamReport>('inspect_periodic_rve', { project: project.path, tolerance: Number(tol) }));
    } catch (e) { setError(String(e)); }
    finally { setChecking(false); }
  }
  return <section className="rve-pane">
    <p>{t('rveSeamHint')}</p>
    <form className="rve-line" onSubmit={e => { e.preventDefault(); void check(); }}>
      <label>{t('rveTolerance')}<input type="number" step="any" min="0" required value={tol} disabled={disabled || checking}
        onChange={e => { setTol(e.target.value); setResult(undefined); setError(''); }}/></label>
      <button className="button" disabled={disabled || checking || !(Number(tol) > 0)}>{t(checking ? 'rveChecking' : 'rveCheck')}</button>
    </form>
    {error && <p className="inline-error" role="alert">{error}</p>}
    {result && <>
      <table><thead><tr>{[t('rveAxis'), t('rveNodes'), t('rveFacets'), t('rveGap')].map(v => <th key={v}>{v}</th>)}</tr></thead>
        <tbody>{result.axes.map(a => <tr key={a.axis}><th scope="row">{a.axis}</th><td>{number.format(a.nodes)}</td>
          <td>{number.format(a.facets)}</td><td>{a.max_gap ? a.max_gap.toExponential(4) : '0'}</td></tr>)}</tbody></table>
      <p role="status">{t(result.moved_nodes ? 'rveCanAlign' : 'rveExact')}{result.moved_nodes > 0 && number.format(result.moved_nodes)}</p>
      {result.nonuniform_grains?.length > 0 && <p className="inline-error" role="alert">
        {t('rveNonuniform')} {result.nonuniform_grains.join(', ')}</p>}
      {result.moved_nodes > 0 && <button className="button primary" disabled={disabled || result.revision !== project.revision}
        onClick={() => void perform('align_periodic_rve', { revision: result.revision, tolerance: result.tolerance }, t('rveAligned'))}>
        {t('rveAlign')}</button>}
    </>}
  </section>;
}

function GrainTexture({ project, disabled, perform }: Props) {
  const { t } = useLanguage();
  const [seed, setSeed] = useState('17');
  const [texture, setTexture] = useState<Texture>();
  const [rows, setRows] = useState<Record<string, string[]>>({});
  const [error, setError] = useState('');
  useEffect(() => {
    let current = true;
    api<Texture>('inspect_grain_texture', { project: project.path }).then(data => {
      if (!current) return;
      setTexture(data);
      setRows(Object.fromEntries(Object.entries(data.degrees).map(([name, row]) => [name, row?.map(String) ?? ['', '', '']])));
    }).catch(e => { if (current) setError(String(e)); });
    return () => { current = false; };
  }, [project.path, project.revision]);
  if (error) return <p className="inline-error" role="alert">{error}</p>;
  if (!texture) return <p role="status">{t('rveReading')}</p>;
  if (!Object.keys(rows).length) return <p>{t('rveNoCrystals')}</p>;
  const locked = disabled || texture.revision !== project.revision;
  const angles = ['φ₁', 'Φ', 'φ₂'];
  return <section className="rve-pane">
    <p>{t('rveTextureHint')}</p>
    <form className="rve-line" onSubmit={e => { e.preventDefault(); void perform('set_grain_texture',
      { revision: texture.revision, seed: Number(seed) }, t('rveTextureSaved')); }}>
      <label>Seed<input required type="number" min="0" max="4294967295" step="1" value={seed} disabled={locked}
        onChange={e => setSeed(e.target.value)}/></label>
      <button className="button" disabled={locked}>{t('rveRandom')}</button>
    </form>
    <form className="rve-pane" onSubmit={e => {
      e.preventDefault();
      const degrees = Object.fromEntries(Object.entries(rows).map(([name, values]) => [name, values.map(Number)]));
      void perform('set_grain_texture', { revision: texture.revision, degrees }, t('rveTextureSaved'));
    }}>
      <div className="rve-table"><table><caption>{t('rveBungeDegrees')}</caption><thead><tr><th>{t('rveGrain')}</th>
        {angles.map(a => <th key={a}>{a}</th>)}</tr></thead>
        <tbody>{Object.entries(rows).map(([name, row]) => <tr key={name}><th scope="row">{name}</th>
          {row.map((v, i) => <td key={i}><input aria-label={name + ' ' + angles[i]} required type="number"
            step="any" value={v} disabled={locked} onChange={e => setRows({ ...rows, [name]: row.map((old,j) => j === i ? e.target.value : old) })}/></td>)}
        </tr>)}</tbody></table></div>
      <button className="button primary" disabled={locked}>{t('rveSaveAngles')}</button>
    </form>
  </section>;
}
