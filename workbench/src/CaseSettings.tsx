import { useEffect, useState, type ReactNode } from 'react';
import { Calculator, ChevronRight, Plus, Trash2, X } from 'lucide-react';
import type { Amplitude, Boundary, Case, Project } from './api';
import BoundaryEditor from './BoundaryEditor';
import { boundaryRows } from './boundaryRows';
import { sumTerms, type CurveChange } from './curveEditing';
import Dropdown from './Dropdown';
import NodalMass from './NodalMass';
import { ParameterCheck, ParameterField } from './ParameterHelp';
import type { HelpTopic } from './parameterHelpContent';
import { useLanguage } from './language';
import type { Action } from './Panels';

export type JsonObject = Record<string, unknown>;
type SectionProps = { data: JsonObject; change: (data: JsonObject) => void; disabled: boolean };
type Message = Parameters<ReturnType<typeof useLanguage>['t']>[0];

export function isObject(value: unknown): value is JsonObject {
  return value !== null && typeof value === 'object' && !Array.isArray(value);
}

export function object(value: unknown): JsonObject { return isObject(value) ? value : {}; }
const strings = (value: unknown) => Array.isArray(value) ? value.filter((item): item is string => typeof item === 'string') : [];
const text = (value: unknown) => typeof value === 'string' ? value : '';
const axes = ['X', 'Y', 'Z'];
const problems = [['three_dimensional', 'threeDimensional'], ['plane_strain', 'planeStrain'],
  ['plane_stress', 'planeStress'], ['axisymmetric', 'axisymmetric']] as const;
const models = [['crystal_plasticity', 'crystalPlasticity'], ['neo_hookean', 'neoHookean'], ['mct', 'mctModel']] as const;
const crystalDefaults = { c11: 107300, c12: 60900, c44: 48300, eta: 5, p: 2, h0: 534, tau0: 60, taus: 108, q: 1.4 };
const outputFields = [['cauchy_stress', 'outputCauchy'], ['von_mises', 'outputMises'],
  ['mean_odqvist', 'outputSlip'], ['region_id', 'outputRegion']] as const;
const MAX_SOLVER_INT = 2_147_483_647;

function fixedStepCount(end: unknown, dt: unknown): number | undefined {
  if (typeof end !== 'number' || !Number.isFinite(end) || end <= 0 ||
      typeof dt !== 'number' || !Number.isFinite(dt) || dt <= 0) return undefined;
  const ratio = end / dt;
  const whole = Math.floor(ratio);
  // For a positive integer this tolerance includes exactly its next larger double.
  return Math.max(1, ratio - whole <= Number.EPSILON * whole ? whole : Math.ceil(ratio));
}

function CaseSection({ title, children, initialOpen }: { title: string; children: ReactNode; initialOpen?: boolean }) {
  return <details className="case-section" open={initialOpen}>
    <summary>{title}<ChevronRight size={15} aria-hidden="true"/></summary>
    <div className="case-section-content">{children}</div>
  </details>;
}

function Choice({ label, topic, value, options, onSelect, disabled }: {
  label: string; topic: HelpTopic; value: unknown; options: ReadonlyArray<readonly [string, Message]>;
  onSelect: (value: string) => void; disabled: boolean;
}) {
  const { t } = useLanguage();
  return <Dropdown field label={label} help={topic} value={text(value)} disabled={disabled}
    options={options.map(([value, name]) => ({ value, label: t(name) }))} onSelect={onSelect}/>;
}

function NumberField({ label, topic, value, set, disabled, integer = false, min, max, invalid }: {
  label: string; topic: HelpTopic; value: unknown; set: (value: number | undefined) => void;
  disabled: boolean; integer?: boolean; min?: number; max?: number; invalid?: boolean;
}) {
  return <ParameterField label={label} topic={topic}><input type="number" step={integer ? 1 : 'any'} min={min} max={max}
    disabled={disabled} aria-invalid={invalid || undefined}
    value={typeof value === 'number' && Number.isFinite(value) ? value : ''}
    onChange={(event) => {
      const input = event.currentTarget;
      if (input.validity.badInput) return;
      set(Number.isFinite(input.valueAsNumber) ? input.valueAsNumber : undefined);
    }}/></ParameterField>;
}

function FrameInterval({ data, change, disabled, label }: SectionProps & { label: string }) {
  const { t } = useLanguage();
  const interval = data.every_n_steps;
  const valid = typeof interval === 'number' && Number.isInteger(interval) && interval >= 1 && interval <= MAX_SOLVER_INT;
  return <div>
    <NumberField label={label} topic="outputInterval" value={interval} disabled={disabled}
      integer min={1} max={MAX_SOLVER_INT} invalid={!valid} set={(every_n_steps) => change({ ...data, every_n_steps })}/>
    {!valid && <p className="inline-error" role="status">{t('outputIntervalInvalid')}</p>}
  </div>;
}

function TextField({ label, topic, value, set, disabled, path }: {
  label: string; topic: HelpTopic; value: unknown; set?: (value: string) => void; disabled: boolean; path?: boolean;
}) {
  return <ParameterField label={label} topic={topic} className={path ? 'case-path' : undefined}>
    <input type="text" spellCheck={false} title={path ? text(value) : undefined}
      value={text(value)} disabled={disabled} readOnly={!set} onChange={(event) => set?.(event.currentTarget.value)}/>
  </ParameterField>;
}

function Toggle({ label, topic, checked, set, disabled }: {
  label: string; topic: HelpTopic; checked: boolean; set: (value: boolean) => void; disabled: boolean;
}) {
  return <ParameterCheck label={label} topic={topic}><input type="checkbox" checked={checked} disabled={disabled}
    onChange={(event) => set(event.currentTarget.checked)}/></ParameterCheck>;
}

function VectorFields({ values, replace, disabled, labels = axes, topics }: {
  values: unknown; replace: (value: unknown[]) => void; disabled: boolean; labels?: string[];
  topics: HelpTopic | readonly [HelpTopic, HelpTopic, HelpTopic];
}) {
  const vector = Array.isArray(values) ? values : [0, 0, 0];
  return <div className="triple-fields">{labels.map((label, index) => <NumberField key={label} label={label}
    topic={typeof topics === 'string' ? topics : topics[index]}
    value={vector[index]} disabled={disabled} set={(value) => replace(labels.map((_, slot) => slot === index ? value : vector[slot]))}/>)}</div>;
}

function MeshSettings({ data, change, disabled, dimension }: SectionProps & { dimension?: number }) {
  const { t } = useLanguage();
  const selectedDimension = data.problem_type === 'three_dimensional' ? 3 : 2;
  return <div className="form-stack">
    <TextField label={t('meshFile')} topic="meshFile" value={data.path} disabled={disabled} path/>
    <Choice label={t('problemType')} topic="problemType" value={data.problem_type} options={problems} disabled={disabled}
      onSelect={(problem_type) => change({ ...data, problem_type })}/>
    {data.problem_type && dimension && dimension !== selectedDimension ? <p className="inline-error">{t('problemMeshMismatch')}</p> : null}
  </div>;
}

export function CalculationSettings({ data, change, disabled, summary }: SectionProps & { summary?: Project['summary'] }) {
  const { t, number, dateLocale } = useLanguage();
  const [showSteps, setShowSteps] = useState(false);
  const mesh = object(data.mesh);
  const time = object(data.time);
  const { dt, t_end: end } = time;
  const steps = fixedStepCount(end, dt);
  const validSteps = steps !== undefined && steps < MAX_SOLVER_INT;
  const stepsText = validSteps ? `${t('timeStepsCount')} — ${number.format(steps)}`
    : t(steps === undefined ? 'timeStepsInvalid' : 'timeStepsOverflow');
  const integration = object(mesh.default_integration);
  const types = summary?.types;
  const simplex = !!(types?.['Tetrahedron 4'] || types?.['Triangle 3']);
  const hourglassAvailable = !simplex || !!(types?.['Hexahedron 8'] || types?.['Quadrilateral 4']);
  const checks = object(data.stability);
  const monitoring = isObject(data.stability) && checks.enabled !== false;
  const setCheck = (key: string, value: unknown) => change({ ...data, stability: { ...checks, [key]: value } });
  const hourglassActive = hourglassAvailable && integration.rule === 'reduced';
  const method = time.mass_damping !== undefined && !(Number(time.damping) > 0) ? 'mass_damping' : 'damping';
  const changeMesh = (patch: JsonObject) => change({ ...data, mesh: { ...mesh, ...patch } });
  return <div className="form-stack">
    <NumberField label={t('meshDensity')} topic="meshDensity" value={mesh.density} min={0} disabled={disabled || mesh.mass_from_dt === true}
      set={(density) => changeMesh({ density })}/>
    <NumberField label={t('uniformNodeMass')} topic="uniformNodeMass" value={mesh.node_mass} min={0} disabled={disabled || mesh.mass_from_dt === true}
      invalid={mesh.node_mass !== undefined && !(Number(mesh.node_mass) > 0)} set={(node_mass) => changeMesh({ node_mass })}/>
    <Toggle label={t('massFromDt')} topic="massFromDt" checked={mesh.mass_from_dt === true} disabled={disabled}
      set={(enabled) => changeMesh(enabled ? { mass_from_dt: true, node_mass: undefined } : { mass_from_dt: undefined })}/>
    <Choice label={t('dampingMethod')} topic="dampingMethod" value={method} disabled={disabled}
      options={[['damping', 'woodDamping'], ['mass_damping', 'centralDamping']]}
      onSelect={(next) => {
        if (next !== method) change({ ...data, time: { ...time, damping: undefined, mass_damping: undefined, [next]: 0 } });
      }}/>
    <div className="bound-fields timing-fields">
      <NumberField label={t('timeStep')} topic="timeStep" value={time.dt} min={0} disabled={disabled}
        set={(dt) => change({ ...data, time: { ...time, dt } })}/>
      <NumberField label={t('dampingCoefficient')} topic="dampingMethod" value={time[method] ?? 0} min={0} disabled={disabled}
        set={(value) => change({ ...data, time: { ...time, [method]: value ?? 0 } })}/>
      <ParameterField label={t('startTime')} topic="startTime"><input type="number" value={0} readOnly/></ParameterField>
      <NumberField label={t('endTime')} topic="endTime" value={time.t_end} min={0} disabled={disabled}
        set={(t_end) => change({ ...data, time: { ...time, t_end } })}/>
    </div>
    {summary?.minimum_cell_inradius != null && <p className="muted">
      {t('smallestInradius')} {new Intl.NumberFormat(dateLocale, { maximumSignificantDigits: 4 }).format(summary.minimum_cell_inradius)}.
      {' '}{t('simplexStepHint')}
    </p>}
    <div className="time-step-count">
      <button className="button compact" type="button" disabled={disabled} onClick={() => setShowSteps(true)}>
        <Calculator size={15} aria-hidden="true"/> {t('showTimeSteps')}
      </button>
      <output className={showSteps && !validSteps ? 'inline-error' : 'muted'}>{showSteps && stepsText}</output>
    </div>
    <FrameInterval label={t('paraViewFrameInterval')} data={object(data.output)} disabled={disabled}
      change={(output) => change({ ...data, output })}/>
    <Choice label={t('integrationRule')} topic="integrationRule" value={integration.rule}
      options={simplex ? [['reduced', 'integrationReduced']] : [['full', 'integrationFull'], ['reduced', 'integrationReduced']]}
      disabled={disabled || simplex && integration.rule === 'reduced'} onSelect={(rule) => changeMesh({
        default_integration: { ...integration, rule, hourglass: rule === 'full' ? undefined : integration.hourglass },
      })}/>
    {simplex && <p className="muted">{t('simplexIntegration')}</p>}
    {hourglassAvailable && <><NumberField label={t('hourglassStiffness')} topic="hourglassStiffness" value={integration.rule === 'full' ? 0 : integration.hourglass ?? 0} min={0}
      disabled={disabled || integration.rule !== 'reduced'}
      set={(hourglass) => changeMesh({ default_integration: { ...integration, hourglass } })}/>
    <button type="button" className="button compact" disabled={disabled || !hourglassActive || !(Number(integration.hourglass) > 0) || !Number.isFinite(3 * Number(integration.hourglass))}
      onClick={() => changeMesh({ default_integration: { ...integration, hourglass: 3 * Number(integration.hourglass) } })}>{t('tripleHourglass')}</button>
    <p className="muted">{t('hourglassHint')}</p></>}
    <Toggle label={t('stabilityControl')} topic="stabilityControl" checked={monitoring} disabled={disabled}
      set={(enabled) => setCheck('enabled', enabled)}/>
    {monitoring && <fieldset className="form-stack">
      {([['courant', 'courantCheck'], ['relaxation', 'relaxationCheck'], ['hourglass', 'hourglassCheck'],
         ['quasistatic', 'quasistaticCheck'], ['smooth_start', 'smoothCheck']] as const)
        .filter(([key]) => key !== 'hourglass' || hourglassActive)
        .map(([key, topic]) => <Toggle key={key} label={t(topic)} topic={topic} checked={checks[key] !== false}
          disabled={disabled} set={(value) => setCheck(key, value)}/>)}
      {hourglassActive && checks.hourglass !== false && <NumberField label={t('hourglassLimit')} topic="hourglassLimit"
        value={checks.hourglass_limit ?? 0.1} min={0} disabled={disabled} set={(v) => setCheck('hourglass_limit', v)}/>}
      {checks.quasistatic !== false && <>
        <NumberField label={t('waveLength')} topic="waveLength" value={checks.travel_length} min={0} disabled={disabled} set={(v) => setCheck('travel_length', v)}/>
        <NumberField label={t('loadRise')} topic="loadRise" value={checks.rise_time} min={0} disabled={disabled} set={(v) => setCheck('rise_time', v)}/>
      </>}
    </fieldset>}
    {(monitoring || mesh.mass_from_dt === true) && Object.values(object(data.materials)).some(m => object(m).type === 'mct') &&
      <NumberField label={t('externalWaveModulus')} topic="externalWaveModulus" value={checks.external_wave_modulus} min={0} disabled={disabled}
        set={(v) => change({ ...data, stability: { ...checks, enabled: monitoring, external_wave_modulus: v } })}/>}
  </div>;
}

function OrientationSettings({ data, change, disabled }: SectionProps) {
  const { t } = useLanguage();
  const orientation = object(data.orientation);
  const mode = orientation.type === 'euler_bunge' ? ('file' in orientation ? 'file' : 'angles')
    : orientation.type === 'cylindrical' ? 'cylindrical' : '';
  const axis = Array.isArray(orientation.axis) ? 'vector' : text(orientation.axis).toUpperCase() || 'Z';
  const update = (patch: JsonObject) => change({ ...data, orientation: { ...orientation, ...patch } });
  return <>
    <Choice label={t('materialOrientation')} topic="materialOrientation" value={mode} disabled={disabled} options={[
      ['', 'globalOrientation'], ['angles', 'bungeAnglesRadians'], ['file', 'orientationCsv'], ['cylindrical', 'cylindricalOrientation'],
    ]} onSelect={(value) => {
      const next = value === 'angles' ? { type: 'euler_bunge', angles: [0, 0, 0] }
        : value === 'file' ? { type: 'euler_bunge', file: '' }
        : value === 'cylindrical' ? { type: 'cylindrical', axis: 'Z', origin: [0, 0, 0] } : undefined;
      change({ ...data, orientation: next });
    }}/>
    {mode === 'angles' && <VectorFields labels={['φ₁', 'Φ', 'φ₂']} topics={['phi1', 'phi', 'phi2']} values={orientation.angles}
      replace={(angles) => update({ angles })} disabled={disabled}/>}
    {mode === 'file' && <TextField label={t('orientationFile')} topic="orientationFile" value={orientation.file}
      set={(file) => update({ file })} disabled={disabled} path/>}
    {mode === 'cylindrical' && <>
      <Dropdown field label={t('orientationAxis')} help="orientationAxis" value={axis} disabled={disabled}
        options={[...axes.map((value) => ({ value, label: value })), { value: 'vector', label: t('orientationVector') }]}
        onSelect={(value) => update({ axis: value === 'vector' ? [0, 0, 1] : value })}/>
      {axis === 'vector' && <VectorFields topics="orientationVector" values={orientation.axis} replace={(axis) => update({ axis })} disabled={disabled}/>}
      <fieldset><legend>{t('orientationOrigin')}</legend><VectorFields topics="orientationOrigin" values={orientation.origin}
        replace={(origin) => update({ origin })} disabled={disabled}/></fieldset>
    </>}
  </>;
}

function GroupRules({ data, change, disabled, groups }: SectionProps & { groups: string[] }) {
  const { t } = useLanguage();
  const [pattern, setPattern] = useState('');
  const rules = strings(data.groups);
  const explicit = Array.isArray(data.groups);
  const options = ['*', ...groups].filter((group) => !rules.includes(group));
  const custom = pattern.trim();
  return <>
    <Choice label={t('materialGroups')} topic="materialGroups" value={explicit ? 'list' : 'implicit'} disabled={disabled}
      options={ [['implicit', 'materialAutomaticGroups'], ['list', 'materialExplicitGroups']] }
      onSelect={(mode) => change({ ...data, groups: mode === 'list' ? [] : undefined })}/>
    {explicit && <>
      {rules.length > 0 && <div className="case-group-rules">{rules.map((rule, index) =>
        <span className="case-group-rule" key={index}>{rule}
          <button type="button" className="icon-btn subtle" aria-label={`${t('removeRule')} ${rule}`} disabled={disabled}
            onClick={() => change({ ...data, groups: rules.filter((_, i) => i !== index) })}><X size={12}/></button>
        </span>)}</div>}
      <Dropdown field label={t('addVolumeGroup')} help="addVolumeGroup" value="" disabled={disabled} onSelect={(name) => change({ ...data, groups: [...rules, name] })}
        options={options.map((name) => ({ value: name, label: name === '*' ? t('allVolumeGroups') : name }))}/>
      <form className="case-group-pattern" onSubmit={(event) => {
        event.preventDefault();
        if (!disabled && custom && !rules.includes(custom)) {
          change({ ...data, groups: [...rules, custom] });
          setPattern('');
        }
      }}>
        <ParameterField label={t('groupPattern')} topic="groupPattern"><input value={pattern} placeholder="grain_*" disabled={disabled}
          onChange={(event) => setPattern(event.currentTarget.value)}/></ParameterField>
        <button className="icon-btn" type="submit" disabled={disabled || !custom || rules.includes(custom)} aria-label={t('addVolumeGroup')}><Plus size={14}/></button>
      </form>
    </>}
  </>;
}

export function MaterialSettings({ data, change, disabled, groups }: SectionProps & { groups: string[] }) {
  const { t } = useLanguage();
  const [selected, setSelected] = useState('');
  const [name, setName] = useState('');
  const names = Object.keys(data);
  const active = Object.hasOwn(data, selected) ? selected : names[0] ?? '';
  const material = object(data[active]);
  const params = object(material.params);
  const newName = name.trim();
  const taken = Object.hasOwn(data, newName);
  const setMaterial = (value: JsonObject) => change({ ...data, [active]: value });
  const setParam = (key: string, value: unknown) => setMaterial({ ...material, params: { ...params, [key]: value } });
  const numericKeys = material.type === 'crystal_plasticity' ? Object.keys(crystalDefaults) as (keyof typeof crystalDefaults)[]
    : material.type === 'neo_hookean' ? ['mu', 'k'] as const : [];
  return <div className="form-stack">
    <div className="case-control-row">
      <Dropdown field label={t('material')} help="material" value={active} disabled={disabled}
        options={names.map((value) => ({ value, label: value }))} onSelect={setSelected}/>
      <button type="button" className="icon-btn" aria-label={t('removeMaterial')} title={t('removeMaterial')}
        disabled={disabled || names.length <= 1} onClick={() => {
          const next = { ...data };
          delete next[active];
          change(next);
        }}><Trash2 size={15}/></button>
    </div>
    {active && <>
      <Choice label={t('materialModel')} topic="materialModel" value={material.type} options={models} disabled={disabled} onSelect={(type) => {
        if (type === material.type) return;
        const values = type === 'crystal_plasticity' ? { ...crystalDefaults }
          : type === 'mct' ? { config_path: '' } : {};
        setMaterial({ ...material, type, params: values });
      }}/>
      {numericKeys.length > 0 && <div className="bound-fields">{numericKeys.map((key) =>
        <NumberField key={key} topic={key} label={key === 'mu' ? t('shearModulus') : key === 'k' ? t('bulkModulus') : key}
          value={params[key]} disabled={disabled} set={(value) => setParam(key, value)}/>)}</div>}
      {material.type === 'crystal_plasticity' && <>
        <Toggle label={t('plasticVolume')} topic="plasticVolume" checked={params.preserve_plastic_volume === true}
          set={(value) => setParam('preserve_plastic_volume', value)} disabled={disabled}/>
        <Toggle label={t('elasticSlipGeometry')} topic="elasticSlipGeometry" checked={params.use_elastic_slip_geometry === true}
          set={(value) => setParam('use_elastic_slip_geometry', value)} disabled={disabled}/>
      </>}
      {material.type === 'mct' && <>
        <TextField label={t('mctConfigPath')} topic="mctConfigPath" value={params.config_path} set={(value) => setParam('config_path', value)} disabled={disabled} path/>
        <p className="muted">{t('mctBuildRequired')}</p>
      </>}
      <GroupRules data={material} change={setMaterial} groups={groups} disabled={disabled}/>
      <OrientationSettings data={material} change={setMaterial} disabled={disabled}/>
    </>}
    <form className="case-group-pattern" onSubmit={(event) => {
      event.preventDefault();
      if (!disabled && newName && !taken) {
        change({ ...data, [newName]: { type: 'crystal_plasticity', params: { ...crystalDefaults } } });
        setSelected(newName);
        setName('');
      }
    }}>
      <ParameterField label={t('materialName')} topic="materialName"><input value={name} disabled={disabled}
        onChange={(event) => setName(event.currentTarget.value)}/></ParameterField>
      <button type="submit" className="icon-btn" disabled={disabled || !newName || taken}
        title={t('addMaterial')} aria-label={t('addMaterial')}><Plus size={15}/></button>
    </form>
    {newName && taken && <p className="inline-error">{t('materialNameTaken')}</p>}
  </div>;
}

function OutputSettings({ data, change, disabled }: SectionProps) {
  const { t } = useLanguage();
  const fields = strings(data.fields);
  return <div className="form-stack">
    <TextField label={t('outputName')} topic="outputName" value={data.stem} set={(stem) => change({ ...data, stem })} disabled={disabled}/>
    <TextField label={t('outputDirectory')} topic="outputDirectory" value={data.directory} set={(directory) => change({ ...data, directory })} disabled={disabled} path/>
    <p className="muted">{t('outputPathHint')}</p>
    <FrameInterval label={t('outputInterval')} data={data} change={change} disabled={disabled}/>
    <fieldset><legend>{t('outputFields')}</legend>{outputFields.map(([key, label]) => <Toggle key={key}
      label={t(label)} topic={label} checked={fields.includes(key)} disabled={disabled} set={(on) => change({
        ...data, fields: on ? [...fields, key] : fields.filter((name) => name !== key),
      })}/>)}</fieldset>
  </div>;
}

function ProbeSettings({ data, change, enabled, enable, groups, dimension, disabled }: SectionProps & {
  enabled: boolean; enable: (value: boolean) => void; groups: string[]; dimension: number;
}) {
  const { t } = useLanguage();
  const fields = Array.isArray(data.fields) ? data.fields : [];
  const names = new Set(fields.map((entry) => object(entry).name));
  function addProbe() {
    let number = fields.length + 1;
    while (names.has(`probe_${number}`)) number++;
    change({ ...data, fields: [...fields, { type: 'displacement', name: `probe_${number}`,
      node_set: groups[0] ?? '', component: 0 }] });
  }
  return <div className="form-stack">
    <Toggle label={t('enableProbes')} topic="enableProbes" checked={enabled} set={enable} disabled={disabled}/>
    {enabled && <>
      <TextField label={t('probesFilename')} topic="probesFilename" value={data.csv} set={(csv) => change({ ...data, csv })} disabled={disabled} path/>
      <p className="muted">{t('probesPathHint')}</p>
      <NumberField label={t('outputInterval')} topic="probeInterval" value={data.every_n_steps} disabled={disabled} integer min={1}
        set={(every_n_steps) => change({ ...data, every_n_steps })}/>
      {fields.map((entry, index) => {
        const probe = object(entry);
        const set = (key: string, value: unknown) => change({
          ...data, fields: fields.map((item, i) => i === index ? { ...probe, [key]: value } : item),
        });
        return <div className="form-stack case-probe" key={index}>
          <div className="case-control-row">
            <TextField label={t('probeName')} topic="probeName" value={probe.name} set={(value) => set('name', value)} disabled={disabled}/>
            <button type="button" className="icon-btn" aria-label={`${t('removeProbe')} ${text(probe.name)}`} disabled={disabled}
              onClick={() => change({ ...data, fields: fields.filter((_, i) => i !== index) })}><Trash2 size={14}/></button>
          </div>
          <Choice label={t('probeType')} topic="probeType" value={probe.type} options={ [['displacement', 'displacement'], ['reaction', 'probeReaction']] }
            onSelect={(type) => set('type', type)} disabled={disabled}/>
          <Dropdown field label={t('probeGroup')} help="probeGroup" value={text(probe.node_set)} disabled={disabled}
            options={groups.map((value) => ({ value, label: value }))} onSelect={(group) => set('node_set', group)}/>
          <Dropdown field label={t('probeComponent')} help="probeComponent" value={probe.component === undefined ? '' : String(probe.component)} disabled={disabled}
            options={axes.slice(0, dimension).map((label, i) => ({ label, value: String(i) }))}
            onSelect={(component) => set('component', Number(component))}/>
        </div>;
      })}
      <button className="button compact" type="button" disabled={disabled} onClick={addProbe}><Plus size={15}/> {t('addProbe')}</button>
    </>}
  </div>;
}

export default function CaseSettings({ data, change, project, disabled, openCurve, curveChange }: SectionProps & {
  project: Project; openCurve: (name?: string, value?: Amplitude) => void; curveChange?: CurveChange;
}) {
  const { t, curveName: displayCurveName, curveType } = useLanguage();
  const [selectedGroup, setSelectedGroup] = useState('');
  const [boundaryTargets, setBoundaryTargets] = useState<string[]>();
  const [curveName, setCurve] = useState('');
  useEffect(() => {
    if (curveChange?.previousName !== undefined) {
      setCurve((current) => current === curveChange.previousName ? curveChange.name : current);
    }
  }, [curveChange]);
  const mesh = object(data.mesh);
  const dimension = mesh.problem_type === 'plane_strain' || mesh.problem_type === 'plane_stress' || mesh.problem_type === 'axisymmetric' ? 2 : 3;
  const actualDimension = project.summary?.dimension;
  const groups = project.summary?.groups ?? [];
  const materialGroups = groups.filter((group) => group.dimension === dimension).map((group) => group.name);
  const probeGroups = groups.filter((group) => group.dimension === dimension || group.dimension === dimension - 1).map((group) => group.name);
  const write = (key: string, value: unknown) => change({ ...data, [key]: value });
  const bc = object(data.boundary_conditions);
  const boundary = bc.boundary === undefined ? [] : bc.boundary;
  const curves = object(bc.amplitudes);
  const curveNames = Object.keys(curves);
  const activeCurve = Object.hasOwn(curves, curveName) ? curveName : curveNames[0] ?? '';
  const selected = object(curves[activeCurve]);
  const curveUsed = (Array.isArray(boundary) && boundary.some((entry) => object(entry).amplitude === activeCurve))
    || Object.values(curves).some((entry) => sumTerms(entry).includes(activeCurve));
  const validBoundary = Array.isArray(boundary) && boundary.every((entry) => isObject(entry) &&
    (typeof entry.group === 'string' || entry.kind === 'periodic' && Array.isArray(entry.H) && entry.H.every(Array.isArray))
    && typeof entry.kind === 'string' && (entry.fix === undefined || Array.isArray(entry.fix))
    && (entry.coordinate_scale === undefined || typeof object(entry.coordinate_scale).axis === 'string'));
  const draftProject = { ...project, case: { ...data, boundary_conditions: { ...bc, boundary, amplitudes: curves } } as Case };
  const openDraftCurve = (name?: string) => openCurve(name, name ? curves[name] as Amplitude : undefined);
  const editBoundary: Action = async (action, args) => {
    if (action === 'save_case' && isObject(args?.case)) {
      write('boundary_conditions', args.case.boundary_conditions);
      return true;
    }
    if (action === 'apply_boundary_conditions' && Array.isArray(boundary) && Array.isArray(args?.conditions)) {
      const additions = args.conditions.flatMap((entry) => {
        const { groups, ...condition } = object(entry);
        if (!Array.isArray(groups)) return [condition];
        const marker = groups.length > 1 ? crypto.getRandomValues(new Uint32Array(4)).join('-') : undefined;
        return groups.map((group) => ({ ...condition, group, _workbench_group: marker }));
      });
      const ids = Array.isArray(args.replace_ids) ? new Set(args.replace_ids) : new Set();
      const removed = new Set(boundaryRows(boundary as Boundary[])
        .filter(({ indices }) => ids.has(indices[0] + 1)).flatMap(({ indices }) => indices));
      const next = boundary.filter((_, index) => !removed.has(index));
      next.splice(Math.min(next.length, ...removed), 0, ...additions);
      write('boundary_conditions', { ...bc, boundary: next });
      return true;
    }
    return false;
  };
  const canEditCurve = (name: string) => {
    const item = object(curves[name]);
    return typeof item.type === 'string' && ['constant', 'ramp', 'table', 'sine', 'one_minus_cos', 'user', 'sum'].includes(item.type)
      && (item.type !== 'sum' || Array.isArray(item.curves) && item.curves.every((term) => typeof term === 'string'))
      && (item.type !== 'table' || Array.isArray(item.points) && item.points.every((point) => Array.isArray(point)))
      && (item.type !== 'user' || isObject(item.params));
  };
  const editCurve = (name?: string) => {
    if (name && !canEditCurve(name)) return;
    openDraftCurve(name);
  };

  return <>
    <CaseSection title={t('mesh')} initialOpen>
      <MeshSettings data={mesh} change={(value) => write('mesh', value)} disabled={disabled} dimension={actualDimension}/>
    </CaseSection>
    <CaseSection title={t('materialsSection')}>
      <MaterialSettings data={object(data.materials)} change={(value) => write('materials', value)} disabled={disabled} groups={materialGroups}/>
    </CaseSection>
    <CaseSection title={t('calculationSettings')}>
      <CalculationSettings data={data} change={change} disabled={disabled} summary={project.summary}/>
      {project.mesh && <NodalMass key={project.mesh} project={project}/>}
    </CaseSection>
    <CaseSection title={t('boundaryConditions')}>
      {validBoundary ? <BoundaryEditor project={draftProject} groups={groups.filter((group) => group.dimension === dimension - 1)}
        dimension={dimension} selected={selectedGroup} select={setSelectedGroup} targets={boundaryTargets} setTargets={setBoundaryTargets}
        perform={editBoundary} disabled={disabled}
        curveChange={curveChange} openCurve={editCurve}/> : <p className="muted">{t('boundaryJsonShape')}</p>}
    </CaseSection>
    <CaseSection title={t('savedCurves')}>
      <div className="form-stack">
        <Dropdown field label={t('amplitude')} help="savedCurve" value={activeCurve}
          options={curveNames.map((value) => ({ value, label: displayCurveName(value, object(curves[value]).type) }))}
          onSelect={setCurve} disabled={disabled}/>
        {activeCurve && <p className="muted">{curveType(selected.type)}</p>}
        <button type="button" className="button compact" disabled={disabled || !canEditCurve(activeCurve)}
          onClick={() => editCurve(activeCurve)}>{t('editCurve')}</button>
        <button type="button" className="button compact" disabled={disabled} onClick={() => editCurve()}><Plus size={15}/> {t('newCurve')}</button>
        {activeCurve && <button type="button" className="button compact subtle" disabled={disabled || curveUsed}
          title={curveUsed ? t('curveInUse') : undefined} onClick={() => {
            const next = { ...curves };
            delete next[activeCurve];
            write('boundary_conditions', { ...bc, amplitudes: next });
          }}>{t('removeCurve')}</button>}
      </div>
    </CaseSection>
    <CaseSection title={t('resultOutput')}>
      <OutputSettings data={object(data.output)} change={(value) => write('output', value)} disabled={disabled}/>
    </CaseSection>
    <CaseSection title={t('probesSection')}>
      <ProbeSettings data={object(data.probes)} change={(value) => write('probes', value)} disabled={disabled}
        enabled={isObject(data.probes)} dimension={dimension} groups={probeGroups}
        enable={(on) => write('probes', on ? { csv: 'probes.csv', every_n_steps: 1,
          fields: [{ type: 'displacement', name: 'probe_1', node_set: probeGroups[0] ?? '', component: 0 }] } : undefined)}/>
    </CaseSection>
  </>;
}
