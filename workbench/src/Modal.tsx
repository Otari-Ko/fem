import { useEffect, useId, useRef, type ReactNode } from 'react';
import { X } from 'lucide-react';
import { useLanguage } from './language';

export default function Modal({ title, children, close, error }: {
  title: string; children: ReactNode; close: () => void; error?: string;
}) {
  const { t } = useLanguage();
  const dialog = useRef<HTMLDialogElement>(null);
  const headingId = useId();
  useEffect(() => {
    dialog.current?.showModal();
    dialog.current?.querySelector<HTMLElement>('[data-initial-focus]')?.focus();
  }, []);
  return <dialog ref={dialog} aria-labelledby={headingId} onCancel={(event) => {
    event.preventDefault();
    event.stopPropagation();
    close();
  }}>
    <header className="dialog-head"><h2 id={headingId}>{title}</h2><button className="icon-btn" type="button" title={t('close')} aria-label={t('close')} onClick={close}><X size={19}/></button></header>
    <div className="dialog-body">{children}{error && <p className="inline-error dialog-error" role="alert">{error}</p>}</div>
  </dialog>;
}
