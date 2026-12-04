import { useId, useState } from 'react';
import { ChevronDown, Play, Plus, Save, Trash2 } from 'lucide-react';
import type { GrainSizeDistribution, Project } from './api';
import Dropdown from './Dropdown';
import type { Action } from './Panels';
import { useLanguage } from './language';

const MAX_BATCH = 32;

export default function GrainConfigurations({ project, maxGrains, disabled, canGenerate, solving, perform, onClose }: {
  project: Project; maxGrains: number; disabled: boolean; canGenerate: boolean; solving: boolean; perform: Action; onClose: () => void;
}) {
  const { t, number, dateLocale } = useLanguage();
  const percent = new Intl.NumberFormat(dateLocale, { style: 'percent', maximumFractionDigits: 2 });
  const advancedId = useId();
  const [advanced, setAdvanced] = useState(false);
  const [mode, setMode] = useState<GrainSizeDistribution['mode']>('mean_size');
  const [monocrystallinity, setMonocrystallinity] = useState(0);
  const [grainCount, setGrainCount] = useState('');
  const [meanFraction, setMeanFraction] = useState('2.5');
  const [checked, setChecked] = useState<string[]>([]);
  const configurations = project.grain_configurations?.items ?? [];
  const selected = configurations.filter(({ id }) => checked.includes(id)).map(({ id }) => id);
  const active = project.grain_configurations?.active;
  const currentGrains = project.summary?.groups.filter(({ dimension }) => dimension === 3).length || 1;
  const revision = project.revision;
  const elementCount = project.summary?.elements ?? 0;
  const mono = elementCount === 1 ? 100 : monocrystallinity;
  const singleCrystal = mono === 100;
  const exactGrainCount = grainCount === '' ? null : Number(grainCount);
  const calculatedFraction = exactGrainCount && exactGrainCount >= 2
    ? Number(((100 - mono) / exactGrainCount).toPrecision(8)) : '';

  return <div className="configuration-manager">
    <p className="muted">{t('grainConfigurationHint')}</p>
    {!!configurations.length && <div className="configuration-list">
      {configurations.map(({ id, name, grain_count, seed, microstructure }) =>
        <div className="configuration-row" key={id} data-active={active === id}>
          <label className="configuration-option">
            <input type="checkbox" checked={selected.includes(id)} aria-label={name}
              disabled={disabled || (selected.length >= MAX_BATCH && !selected.includes(id))}
              onChange={(event) => setChecked(event.currentTarget.checked ? [...selected, id] : selected.filter((key) => id !== key))}/>
            <span className="configuration-label">
              <strong>{name}</strong>
              <small>{t('grainPartitionCount')} · {number.format(grain_count)}{seed != null && ` · seed ${seed}`}</small>
              {microstructure && <small>
                {microstructure.settings.mode === 'bimodal' ? <>
                  {t('grainSizeLarge')} {number.format(microstructure.large_grains)} · {t('grainSizeSmall')}{' '}
                  {number.format(grain_count - microstructure.large_grains)} · {t('grainSizeLargeMeasured')} {percent.format(microstructure.large_volume_fraction)}
                </> : <>
                  {t('grainSizeLargest')} {percent.format(microstructure.largest_grain_fraction)}
                  {grain_count > microstructure.large_grains && ` · ${t('grainSizeMeasuredMean')} ${percent.format(
                    (1 - microstructure.large_volume_fraction) / (grain_count - microstructure.large_grains))}`}
                </>}
              </small>}
            </span>
          </label>
          {active === id ? <span className="configuration-active">{t('grainConfigurationActive')}</span>
            : <button className="button compact" type="button" disabled={disabled}
                onClick={async () => {
                  if (await perform('select_grain_configuration', { revision, configuration_id: id })) onClose();
                }}>
                {t('grainConfigurationView')}
              </button>}
          <button className="icon-btn compact" type="button" disabled={disabled}
            title={t('grainConfigurationRemove')} aria-label={`${t('grainConfigurationRemove')} · ${name}`}
            onClick={() => void perform('remove_grain_configuration', { revision, configuration_id: id }, t('grainConfigurationRemoved'))}>
            <Trash2 size={14}/>
          </button>
        </div>
      )}
    </div>}
    {!!configurations.length && <div className="configuration-actions">
      {configurations.length <= MAX_BATCH && <label>
        <input type="checkbox" disabled={disabled} checked={selected.length === configurations.length}
          onChange={(event) => setChecked(event.currentTarget.checked ? configurations.map(({ id }) => id) : [])}/>
        {t('grainConfigurationSelected')}
      </label>}
      <button className="button primary" type="button" disabled={disabled || solving || !selected.length}
        onClick={async () => {
          if (await perform('start_grain_batch', { configuration_ids: selected }, t('grainConfigurationBatchStarted'))) onClose();
        }}><Play size={14}/> {t('grainConfigurationBatch')}{!!selected.length && ` · ${number.format(selected.length)}`}</button>
    </div>}
    {canGenerate && <details className="configuration-form" open={!configurations.length}>
      <summary>{t('grainConfigurationGenerate')}</summary>
      <form onSubmit={async (event) => {
        event.preventDefault();
        const fields = new FormData(event.currentTarget);
        const parameters = { revision, count: Number(fields.get('count')), seed: Number(fields.get('seed')),
          prefix: String(fields.get('prefix')), randomize_orientations: fields.has('randomize') };
        if (!advanced) {
          await perform('generate_grain_configurations', { ...parameters, grain_count: Number(fields.get('grain_count')) }, t('grainConfigurationGenerated'));
          return;
        }
        const largeVolume = fields.get('large_volume_fraction');
        const distribution: GrainSizeDistribution = mode === 'mean_size' ? {
          mode, monocrystallinity: mono / 100,
          ...(singleCrystal ? {} : exactGrainCount === null
            ? { mean_grain_fraction: Number(meanFraction) / 100 } : { grain_count: exactGrainCount }),
        } : {
          mode, large_grains: Number(fields.get('large_grains')), small_grains: Number(fields.get('small_grains')),
          large_volume_fraction: largeVolume ? Number(largeVolume) / 100 : null,
        };
        await perform('generate_grain_configurations', { ...parameters, distribution }, t('grainConfigurationGenerated'));
      }}>
        <div className="configuration-fields">
          <label className="parameter-field">{t('grainConfigurationCount')}
            <input name="count" type="number" min={1} max={MAX_BATCH} defaultValue={3} required disabled={disabled}/>
          </label>
          {!advanced && <label className="parameter-field">{t('grainConfigurationGrains')}
            <input name="grain_count" type="number" min={1} max={maxGrains} defaultValue={Math.min(maxGrains, currentGrains)}
              required disabled={disabled}/>
          </label>}
          <label className="parameter-field">{t('grainConfigurationSeed')}
            <input name="seed" type="number" min={Number.MIN_SAFE_INTEGER} max={Number.MAX_SAFE_INTEGER - MAX_BATCH}
              defaultValue={17} required disabled={disabled}/>
          </label>
          <label className="parameter-field">{t('grainConfigurationPrefix')}
            <input name="prefix" maxLength={62} defaultValue={t('grainConfigurationDefaultPrefix')} required disabled={disabled}/>
          </label>
        </div>
        <button className="button compact configuration-advanced-toggle" type="button"
          aria-expanded={advanced} aria-controls={advancedId} onClick={() => setAdvanced((open) => !open)}>
          <ChevronDown size={14} aria-hidden="true"/> {t('grainConfigurationAdvanced')}
        </button>
        {advanced && <div id={advancedId} className="configuration-advanced">
          <Dropdown<GrainSizeDistribution['mode']> field label={t('grainSizeMode')} value={mode}
            onSelect={setMode} disabled={disabled} options={[
              { value: 'mean_size', label: t('grainSizeMeanMode') },
              ...(elementCount >= 2 ? [{ value: 'bimodal' as const, label: t('grainSizeBimodalMode') }] : []),
            ]}/>
          {mode === 'mean_size' ? <>
            <div className="configuration-fields configuration-size-fields">
              <label className="parameter-field">{t('grainSizeExactCount')}
                <input name="exact_grain_count" type="number" min={singleCrystal ? 1 : 2} max={elementCount}
                  value={singleCrystal ? 1 : grainCount} placeholder={t('grainSizeAutomatic')}
                  onChange={(event) => setGrainCount(event.target.value)} disabled={disabled || singleCrystal}/>
              </label>
              <label className="parameter-field">{t(exactGrainCount !== null && !singleCrystal ? 'grainSizeDerivedFraction' : 'grainSizeMeanFraction')}
                <input name="mean_grain_fraction" type="number" min={0} max={50} step="any"
                  value={singleCrystal ? '' : exactGrainCount !== null ? calculatedFraction : meanFraction}
                  placeholder={singleCrystal ? '—' : undefined}
                  onChange={(event) => {
                    setMeanFraction(event.target.value);
                    event.currentTarget.setCustomValidity(event.currentTarget.valueAsNumber === 0 ? t('grainSizePositive') : '');
                  }}
                  required={exactGrainCount === null && !singleCrystal} readOnly={exactGrainCount !== null}
                  disabled={disabled || singleCrystal}/>
              </label>
            </div>
            <label className="configuration-slider">
              <span>{t('grainSizeMonocrystallinity')} <output>{percent.format(mono / 100)}</output></span>
              <input name="monocrystallinity" type="range" min={0} max={100} step={1} value={mono}
                aria-label={t('grainSizeMonocrystallinity')} aria-valuetext={percent.format(mono / 100)}
                onChange={(event) => setMonocrystallinity(event.target.valueAsNumber)} disabled={disabled || elementCount === 1}/>
              <small aria-hidden="true"><span>{t('grainSizeFine')}</span><span>{t('grainSizeSingle')}</span></small>
            </label>
          </> : <div className="configuration-fields">
            <label className="parameter-field">{t('grainSizeLargeCount')}
              <input name="large_grains" type="number" min={1} max={elementCount - 1} defaultValue={Math.min(3, elementCount - 1)}
                required disabled={disabled}/>
            </label>
            <label className="parameter-field">{t('grainSizeSmallCount')}
              <input name="small_grains" type="number" min={1} max={elementCount - 1} defaultValue={Math.min(27, Math.max(1, elementCount - 3))}
                required disabled={disabled}/>
            </label>
            <label className="parameter-field configuration-volume-field">{t('grainSizeLargeVolume')}
              <input name="large_volume_fraction" type="number" min={0} max={100} step="any"
                placeholder={t('grainSizeAutomatic')} disabled={disabled}/>
            </label>
          </div>}
        </div>}
        <div className="configuration-actions">
          <label><input type="checkbox" name="randomize" disabled={disabled}/>{t('grainConfigurationRandomize')}</label>
          <button className="button" disabled={disabled}><Plus size={15}/> {t('grainConfigurationGenerate')}</button>
        </div>
      </form>
    </details>}
    <details className="configuration-form" open={!canGenerate && !configurations.length}>
      <summary>{t('grainConfigurationSave')}</summary>
      <form onSubmit={async (event) => {
        event.preventDefault();
        const form = event.currentTarget;
        const name = String(new FormData(form).get('name'));
        if (await perform('save_grain_configuration', { revision, name }, t('grainConfigurationSaved'))) form.reset();
      }}>
        <label className="parameter-field">{t('grainConfigurationName')}
          <input name="name" maxLength={80} required disabled={disabled}/>
        </label>
        <div className="configuration-actions">
          <button className="button" disabled={disabled}><Save size={15}/> {t('grainConfigurationSave')}</button>
        </div>
      </form>
    </details>
  </div>;
}
