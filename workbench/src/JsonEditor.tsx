import { useEffect, useMemo, useState } from 'react';
import { createPortal } from 'react-dom';
import { Braces, Check, FileCode2 } from 'lucide-react';
import AmplitudeEditor from './AmplitudeEditor';
import { updateCurve, updateCurveReference, type CurveChange } from './curveEditing';
import CaseSettings, { isObject, object, type JsonObject } from './CaseSettings';
import { Modal, type Action } from './Panels';
import type { Amplitude, Project } from './api';
import { useLanguage } from './language';

export default function JsonEditor({ project, settingsHost, perform, disabled }: {
  project: Project; settingsHost: HTMLDivElement | null; perform: Action; disabled: boolean;
}) {
  const { t } = useLanguage();
  const saved = useMemo(() => JSON.stringify(project.case, null, 2), [project.case]);
  const [draft, setDraft] = useState(saved);
  const [revision, setRevision] = useState(project.revision);
  const [dirty, setDirty] = useState(false);
  const [curveDialog, setCurveDialog] = useState<{ name?: string; value?: Amplitude; error?: string }>();
  const [curveChange, setCurveChange] = useState<CurveChange>();

  useEffect(() => {
    if (dirty) return;
    setDraft(saved);
    setRevision(project.revision);
  }, [dirty, saved, project.revision]);

  const parsed = useMemo(() => {
    try {
      const data: unknown = JSON.parse(draft);
      return isObject(data) ? { data } : {};
    } catch (error) {
      return { error: error instanceof Error ? error.message : String(error) };
    }
  }, [draft]);
  const data = parsed.data;
  const display = Boolean(project.case);
  const update = (value: string) => {
    setDraft(value);
    setDirty(true);
  };
  const change = (value: JsonObject) => update(JSON.stringify(value, null, 2));
  const boundary = object(data?.boundary_conditions);
  const amplitudes = object(boundary.amplitudes);
  const openCurve = (name?: string, value?: Amplitude) => setCurveDialog({ name, value });

  async function apply() {
    if (!data || !dirty || disabled) return;
    if (await perform('save_case', { case: data, revision }, t('inputJsonApplied'))) setDirty(false);
  }

  return <>
    <header className="pane-head json-heading">
      <div><FileCode2 size={17}/><h2>{t('inputJson')}</h2></div>
      <div className="head-actions">
        {dirty && <button className="button subtle" disabled={disabled} onClick={() => setDirty(false)}>{t('discardChanges')}</button>}
        <button className="button primary" disabled={!display || disabled || !dirty || !data} onClick={() => void apply()}>
          <Check size={16}/> {t('apply')}
        </button>
      </div>
    </header>
    {display ? <>
      {dirty && !data && <div className="json-issue" role="alert">{parsed.error ?? t('jsonObjectRequired')}</div>}
      <textarea className="json-editor" aria-label={t('inputJson')} spellCheck={false} value={draft}
        disabled={disabled} onChange={(event) => update(event.target.value)}/>
    </> : <div className="empty-panel"><Braces size={34}/><p>{t('meshRequiredForJson')}</p></div>}
    {settingsHost && createPortal(display && data
      ? <CaseSettings data={data} change={change} project={project} disabled={disabled}
          openCurve={openCurve} curveChange={curveChange}/>
      : <p className="muted">{t(display ? 'settingsInvalidJson' : 'meshRequiredForJson')}</p>, settingsHost)}
    {curveDialog && data && <Modal title={t(curveDialog.name ? 'editCurve' : 'newCurve')}
      error={curveDialog.error} close={() => setCurveDialog(undefined)}>
      <AmplitudeEditor curves={amplitudes as Record<string, Amplitude>} duration={object(data.time).t_end} busy={disabled}
        initial={curveDialog.name && curveDialog.value ? { name: curveDialog.name, curve: curveDialog.value } : undefined}
        onSave={async (name, value) => {
          const previousName = curveDialog.name;
          if (previousName !== undefined && (!Object.hasOwn(amplitudes, previousName)
            || JSON.stringify(amplitudes[previousName]) !== JSON.stringify(curveDialog.value))) {
            setCurveDialog({ ...curveDialog, error: t('curveChangedElsewhere') });
            return;
          }
          const nextCurve = { name, previousName };
          const conditions = boundary.boundary ?? [];
          change({ ...data, boundary_conditions: { ...boundary,
            boundary: Array.isArray(conditions) ? conditions.map((condition: unknown) => updateCurveReference(condition, nextCurve)) : conditions,
            amplitudes: updateCurve<unknown>(amplitudes, nextCurve, value) } });
          if (name !== previousName) setCurveChange(nextCurve);
          setCurveDialog(undefined);
        }}/>
    </Modal>}
  </>;
}
