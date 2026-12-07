import { useState, type FormEvent } from 'react';
import { Plus } from 'lucide-react';
import type { Point } from './api';
import { useLanguage } from './language';
import { ParameterField } from './ParameterHelp';

const AXES = ['X', 'Y', 'Z'] as const;
const ANGLES = ['φ₁', 'Φ', 'φ₂'] as const;
const ANGLE_TOPICS = ['phi1', 'phi', 'phi2'] as const;
const PARAMETERS = ['c11', 'c12', 'c44', 'eta', 'p', 'h0', 'tau0', 'taus', 'q'] as const;
const NAME_PATTERN = '[A-Za-z][A-Za-z0-9_\\-]{0,47}';

type Shape = { group: string; center: Point; radius: number };
type Material = { name: string; angles: Point; params: Record<string, number> };

export default function InclusionEditor({ bounds, revision, busy, onInput, onCreate }: {
  bounds?: number[]; revision: number; busy: boolean;
  onInput: () => void;
  onCreate: (shape: Shape, material: Material, revision: number) => Promise<void>;
}) {
  const { t } = useLanguage();
  const [mesh] = useState(() => {
    const min = bounds?.slice(0, 3) ?? [0, 0, 0];
    const sizes = min.map((start, axis) => (bounds?.[axis + 3] ?? 1) - start);
    return { center: min.map((start, axis) => start + sizes[axis] / 2),
      radius: Math.min(...sizes) / 4, revision };
  });

  function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    if (busy) return;
    const values = new FormData(event.currentTarget);
    const numeric = (name: string) => Number(values.get(name));
    const shape: Shape = {
      group: String(values.get('group')),
      center: AXES.map(numeric) as Point,
      radius: numeric('radius'),
    };
    const material: Material = {
      name: String(values.get('material')),
      angles: ANGLES.map(numeric) as Point,
      params: Object.fromEntries(PARAMETERS.map((name) => [name, numeric(name)])),
    };
    void onCreate(shape, material, mesh.revision);
  }

  return <form className="form-stack inclusion-form" onSubmit={submit} onInput={onInput}>
    <div className="bound-fields">
      <ParameterField label={t('inclusionGroup')} topic="inclusionGroup"><input data-initial-focus name="group" placeholder="grain_inclusion"
        required pattern={NAME_PATTERN} title="A–Z, a–z, 0–9, _, -" disabled={busy}/></ParameterField>
      <ParameterField label={t('inclusionMaterial')} topic="inclusionMaterial"><input name="material" placeholder="copper"
        required pattern={NAME_PATTERN} title="A–Z, a–z, 0–9, _, -" disabled={busy}/></ParameterField>
    </div>
    <fieldset>
      <legend>{t('inclusionCenter')}</legend>
      <div className="triple-fields">{AXES.map((axis, index) => <ParameterField key={axis} label={axis} topic="inclusionCenter">
        <input name={axis} type="number" step="any" required defaultValue={mesh.center[index]} disabled={busy}/>
      </ParameterField>)}</div>
    </fieldset>
    <ParameterField label={t('inclusionRadius')} topic="inclusionRadius"><input name="radius" type="number" step="any" min="0" required
      defaultValue={mesh.radius} disabled={busy}/></ParameterField>
    <p className="muted">{t('inclusionMeshHint')}</p>
    <fieldset>
      <legend>{t('inclusionAngles')}</legend>
      <div className="triple-fields">{ANGLES.map((angle, index) => <ParameterField key={angle} label={angle} topic={ANGLE_TOPICS[index]}>
        <input name={angle} type="number" step="any" required defaultValue={0} disabled={busy}/>
      </ParameterField>)}</div>
    </fieldset>
    <fieldset>
      <legend>{t('inclusionParameters')}</legend>
      <div className="triple-fields">{PARAMETERS.map((name) => <ParameterField key={name} label={name} topic={name}>
        <input name={name} type="number" step="any" required disabled={busy}/>
      </ParameterField>)}</div>
    </fieldset>
    <p className="muted">{t('inclusionDensityHint')}</p>
    <footer className="form-footer"><button className="button primary" disabled={busy}>
      <Plus size={16}/> {t('addInclusion')}
    </button></footer>
  </form>;
}
