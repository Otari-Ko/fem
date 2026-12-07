import { cloneElement, useId, useRef, useState, type ReactElement, type ReactNode } from 'react';
import { createPortal } from 'react-dom';
import { CircleHelp } from 'lucide-react';
import { useLanguage } from './language';
import Modal from './Modal';
import { parameterHelp, type HelpTopic } from './parameterHelpContent';

export function HelpButton({ label, topic }: { label: string; topic: HelpTopic }) {
  const { t, dateLocale } = useLanguage();
  const [open, setOpen] = useState(false);
  const button = useRef<HTMLButtonElement>(null);
  const caption = `${t('parameterHelpFor')} ${label}`;
  const paragraphs = parameterHelp[topic][dateLocale === 'en-US' ? 'en' : 'ru'];

  function close() {
    setOpen(false);
    requestAnimationFrame(() => button.current?.focus());
  }

  return <>
    <button ref={button} className="parameter-help" type="button" aria-haspopup="dialog"
      aria-label={caption} title={caption} onClick={() => setOpen(true)}>
      <CircleHelp size={15} aria-hidden="true"/>
    </button>
    {open && createPortal(<Modal title={label} close={close}>
      <div className="parameter-help-content">
        {paragraphs.map((paragraph) => <p key={paragraph}>{paragraph}</p>)}
      </div>
    </Modal>, document.body)}
  </>;
}

export function ParameterLabel({ label, topic, htmlFor }: { label: string; topic: HelpTopic; htmlFor?: string }) {
  return <span className="parameter-label">
    {htmlFor ? <label htmlFor={htmlFor}>{label}</label> : <span>{label}</span>}
    <HelpButton label={label} topic={topic}/>
  </span>;
}

export function ParameterField({ label, topic, children, className }: {
  label: string; topic: HelpTopic; children: ReactElement<{ id?: string }>; className?: string;
}) {
  const id = useId();
  return <div className={className ? `parameter-field ${className}` : 'parameter-field'}>
    <ParameterLabel label={label} topic={topic} htmlFor={id}/>
    {cloneElement(children, { id })}
  </div>;
}

export function ParameterCheck({ label, topic, children }: { label: string; topic: HelpTopic; children: ReactNode }) {
  return <div className="parameter-check">
    <label className="check-inline">{children} {label}</label>
    <HelpButton label={label} topic={topic}/>
  </div>;
}
