import { useEffect, useState } from 'react';
import { api, type Project } from './api';
import { useLanguage } from './language';
import { ParameterField } from './ParameterHelp';

type MassReport = { total: number; minimum: number; maximum: number; node_mass?: number };

export default function NodalMass({ project }: { project: Project }) {
  const { t, dateLocale } = useLanguage();
  const [open, setOpen] = useState(false);
  const [node, setNode] = useState('');
  const [tag, setTag] = useState<number>();
  const [result, setResult] = useState<MassReport>();
  const [error, setError] = useState('');
  const { path, mesh } = project;
  const meshSettings = project.case?.mesh;
  const problem = meshSettings?.problem_type;
  const density = meshSettings?.density;
  const uniformMass = meshSettings?.node_mass;
  const integration = meshSettings?.default_integration as { rule?: string } | undefined;
  const rule = integration?.rule;
  const format = new Intl.NumberFormat(dateLocale, { maximumSignificantDigits: 8 });

  useEffect(() => {
    if (!open || !mesh) return;
    let active = true;
    setResult(undefined);
    setError('');
    void api<MassReport>('mesh_nodal_mass', { project: path, node_tag: tag }).then((report) => {
      if (active) setResult(report);
    }).catch((failure: unknown) => { if (active) setError(String(failure)); });
    return () => { active = false; };
  }, [open, path, mesh, problem, density, uniformMass, rule, tag, project.revision]);

  return <details className="nodal-mass" onToggle={(event) => setOpen(event.currentTarget.open)}>
    <summary>{t('nodalMass')}</summary>
    <p className="muted">{t(meshSettings?.mass_from_dt ? 'fittedMassHint' : uniformMass === undefined ? 'nodalMassHint' : 'uniformMassHint')}</p>
    <form className="case-group-pattern" onSubmit={(event) => { event.preventDefault(); setTag(Number(node)); }}>
      <ParameterField label={t('meshNodeTag')} topic="meshNodeTag"><input type="number" step={1} min={1} max={2147483647}
        required value={node} onChange={(event) => setNode(event.currentTarget.value)}/></ParameterField>
      <button type="submit" className="button compact">{t('showNodeMass')}</button>
    </form>
    {error ? <p className="inline-error" role="alert">{error}</p> : result ? <dl aria-live="polite">
      <div><dt>{t('totalMass')}</dt><dd>{format.format(result.total)}</dd></div>
      <div><dt>{t('nodeMassRange')}</dt><dd>{format.format(result.minimum)} – {format.format(result.maximum)}</dd></div>
      {tag !== undefined && <div><dt>{t('nodeMass')} {tag}</dt>
        <dd>{result.node_mass === undefined ? t('meshNodeMissing') : format.format(result.node_mass)}</dd></div>}
    </dl> : <p className="muted" role="status">{t('nodalMassLoading')}</p>}
  </details>;
}
