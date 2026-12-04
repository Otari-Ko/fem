import { useId, useLayoutEffect, useRef, useState, type KeyboardEvent, type ReactNode } from 'react';
import { Check, ChevronDown } from 'lucide-react';
import { ParameterLabel } from './ParameterHelp';
import type { HelpTopic } from './parameterHelpContent';

type Option<T> = { value: T; label: string; lang?: string };
type Group<T> = { label?: string; options: Option<T>[] };

type Selection<T> = { value: T; onSelect: (value: T) => void; values?: never; onToggle?: never }
  | { values: readonly T[]; onToggle: (value: T) => void; value?: never; onSelect?: never };

export default function Dropdown<T extends string>({ label, value, values, options, groups, onSelect, onToggle, disabled, field, help,
  leading, className, initialFocus, placeholder }: Selection<T> & {
  label: string;
  options?: Option<T>[];
  groups?: Group<T>[];
  disabled?: boolean;
  field?: boolean;
  help?: HelpTopic;
  leading?: ReactNode;
  className?: string;
  initialFocus?: boolean;
  placeholder?: string;
}) {
  const [open, setOpen] = useState(false);
  const picker = useRef<HTMLDivElement>(null);
  const trigger = useRef<HTMLButtonElement>(null);
  const menu = useRef<HTMLDivElement>(null);
  const search = useRef({ prefix: '', time: 0 });
  const id = useId();
  const menuId = `${id}-options`;
  const menuGroups = (groups ?? [{ options: options ?? [] }]).filter((group) => group.options.length);
  const isSelected = (option: T) => values ? values.includes(option) : option === value;
  const selected = menuGroups.flatMap((group) => group.options).filter((option) => isSelected(option.value));
  const text = selected.map((option) => option.label).join(', ') || value || placeholder || label;
  const unavailable = disabled || !menuGroups.length;
  const expanded = open && !unavailable;

  function close(restoreFocus: boolean) {
    if (restoreFocus) trigger.current?.focus();
    setOpen(false);
  }

  useLayoutEffect(() => {
    if (!expanded) {
      if (open) close(true);
      return;
    }
    const popup = menu.current;
    const anchor = trigger.current;
    if (!popup || !anchor) return;

    function place() {
      if (!popup || !anchor) return;
      const rect = anchor.getBoundingClientRect();
      if (rect.bottom <= 0 || rect.top >= window.innerHeight) {
        setOpen(false);
        return;
      }
      const width = Math.min(Math.max(rect.width, 208), window.innerWidth - 16);
      popup.style.width = `${width}px`;
      const below = window.innerHeight - rect.bottom - 14;
      const above = rect.top - 14;
      const fitAbove = below < Math.min(popup.scrollHeight + 2, 260) && above > below;
      const left = Math.max(8, Math.min(rect.left, window.innerWidth - width - 8));
      Object.assign(popup.style, {
        left: `${left}px`,
        top: fitAbove ? 'auto' : `${rect.bottom + 6}px`,
        bottom: fitAbove ? `${window.innerHeight - rect.top + 6}px` : 'auto',
        maxHeight: `${Math.min(260, Math.max(0, fitAbove ? above : below))}px`,
      });
    }

    popup.showPopover?.();
    place();
    search.current = { prefix: '', time: 0 };
    (popup.querySelector<HTMLButtonElement>('[aria-selected="true"]') ??
      popup.querySelector<HTMLButtonElement>('[role="option"]'))?.focus();
    const dismiss = (event: PointerEvent) => {
      if (event.target instanceof Node && !picker.current?.contains(event.target)) setOpen(false);
    };
    const reposition = (event: Event) => {
      if (event.target !== popup) place();
    };
    document.addEventListener('pointerdown', dismiss);
    window.addEventListener('resize', place);
    window.addEventListener('scroll', reposition, true);
    return () => {
      document.removeEventListener('pointerdown', dismiss);
      window.removeEventListener('resize', place);
      window.removeEventListener('scroll', reposition, true);
    };
  }, [expanded, open]);

  function navigate(event: KeyboardEvent<HTMLDivElement>) {
    if (event.key === 'Escape' || event.key === 'Tab') {
      if (event.key === 'Escape') {
        event.preventDefault();
        event.stopPropagation();
      }
      close(true);
      return;
    }
    const buttons = Array.from(event.currentTarget.querySelectorAll<HTMLButtonElement>('[role="option"]'));
    const index = buttons.findIndex((option) => option === document.activeElement);
    if (event.key.length === 1 && event.key !== ' ' && !event.altKey && !event.ctrlKey && !event.metaKey) {
      event.preventDefault();
      const time = performance.now();
      const letter = event.key.toLocaleLowerCase();
      const previous = time - search.current.time < 600 ? search.current.prefix : '';
      const prefix = previous === letter ? letter : previous + letter;
      search.current = { prefix, time };
      const rotated = [...buttons.slice(index + 1), ...buttons.slice(0, index + 1)];
      const current = buttons[index];
      const matches = (button: HTMLButtonElement) => button.textContent?.trim().toLocaleLowerCase().startsWith(prefix);
      (prefix.length > 1 && current && matches(current) ? current : rotated.find(matches))?.focus();
      return;
    }
    if (!['ArrowDown', 'ArrowUp', 'Home', 'End'].includes(event.key)) return;
    event.preventDefault();
    const step = event.key === 'ArrowUp' ? -1 : 1;
    const next = event.key === 'Home' ? 0
      : event.key === 'End' ? buttons.length - 1
      : (index + step + buttons.length) % buttons.length;
    buttons[next]?.focus();
  }

  return <div className={className ? `dropdown ${className}` : 'dropdown'} ref={picker} onBlur={(event) => {
    if (event.relatedTarget && !event.currentTarget.contains(event.relatedTarget)) setOpen(false);
  }}>
    {field && (help ? <ParameterLabel label={label} topic={help} htmlFor={id}/>
      : <label htmlFor={id} className="dropdown-label">{label}</label>)}
    <button id={id} type="button" className="button compact dropdown-trigger" ref={trigger}
      data-initial-focus={initialFocus || undefined}
      aria-label={selected.length || value ? `${label}: ${text}` : label} aria-haspopup="listbox" aria-expanded={expanded}
      aria-controls={expanded ? menuId : undefined} aria-disabled={!!unavailable} title={field ? text : label}
      onClick={() => { if (!unavailable) setOpen(!open); }}
      onKeyDown={(event) => {
        if (!unavailable && !open && (event.key === 'ArrowDown' || event.key === 'ArrowUp')) {
          event.preventDefault();
          setOpen(true);
        }
      }}>
      {leading}
      <span className="dropdown-value" lang={selected.length === 1 ? selected[0].lang : undefined}>{text}</span>
      <ChevronDown className="dropdown-chevron" size={14} aria-hidden="true"/>
    </button>
    {expanded && <div className="dropdown-menu" id={menuId} ref={menu} role="listbox" aria-label={label} aria-multiselectable={values ? true : undefined}
      popover="manual" onKeyDown={navigate}>
      {menuGroups.map((group) => <div className="dropdown-group" key={group.label ?? ''} role={group.label ? 'group' : undefined} aria-label={group.label}>
        {group.label && <div className="dropdown-group-label" aria-hidden="true">{group.label}</div>}
        {group.options.map((option) => <button type="button" className="dropdown-option" key={option.value}
          role="option" aria-selected={isSelected(option.value)} tabIndex={-1} onClick={() => {
            if (onToggle) {
              onToggle(option.value);
              return;
            }
            close(true);
            if (option.value !== value) onSelect?.(option.value);
          }}>
          <span lang={option.lang}>{option.label}</span>
          {isSelected(option.value) && <Check size={14} aria-hidden="true"/>}
        </button>)}
      </div>)}
    </div>}
  </div>;
}
