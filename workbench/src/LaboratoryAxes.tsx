import { useRef, useState, type RefObject } from 'react';
import { useLanguage } from './language';

type Position = { x: number; y: number };
type Drag = { pointerId: number; offsetX: number; offsetY: number; position?: Position };
const POSITION_KEY = 'fem-workbench.lab-axes-position';
const clamp = (value: number) => Math.min(1, Math.max(0, value));
const KEY_DIRECTIONS = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] } as const;

function savedPosition(): Position | undefined {
  try {
    const position: unknown = JSON.parse(localStorage.getItem(POSITION_KEY) ?? 'null');
    if (position && typeof position === 'object' && 'x' in position && 'y' in position
      && typeof position.x === 'number' && typeof position.y === 'number') {
      return { x: clamp(position.x), y: clamp(position.y) };
    }
  } catch {
    return undefined;
  }
}

function savePosition(position: Position) {
  try {
    localStorage.setItem(POSITION_KEY, JSON.stringify(position));
  } catch {
    // The marker still moves when browser storage is unavailable.
  }
}

function relativePosition(marker: HTMLElement, left: number, top: number): Position {
  const viewport = marker.parentElement!.getBoundingClientRect();
  return {
    x: clamp((left - viewport.left) / Math.max(1, viewport.width - marker.offsetWidth)),
    y: clamp((top - viewport.top) / Math.max(1, viewport.height - marker.offsetHeight)),
  };
}

export default function LaboratoryAxes({ canvas, hidden }: { canvas: RefObject<HTMLCanvasElement | null>; hidden: boolean }) {
  const { t } = useLanguage();
  const [position, setPosition] = useState(savedPosition);
  const [dragging, setDragging] = useState(false);
  const drag = useRef<Drag | undefined>(undefined);
  const hint = t('moveLabAxes');

  // Use the same fraction of the viewport and the marker size so its edges stay inside on resize.
  const style = position && {
    left: `${position.x * 100}%`, top: `${position.y * 100}%`, right: 'auto',
    transform: `translate(${-position.x * 100}%, ${-position.y * 100}%)`,
  };

  return <div className={dragging ? 'lab-axes dragging' : 'lab-axes'} hidden={hidden} style={style}
    role="img" aria-label={t('labAxes')} aria-description={hint} title={hint} tabIndex={0}
    onPointerDown={(event) => {
      if (event.button !== 0 || drag.current) return;
      const marker = event.currentTarget;
      const box = marker.getBoundingClientRect();
      marker.setPointerCapture(event.pointerId);
      drag.current = { pointerId: event.pointerId, offsetX: event.clientX - box.left, offsetY: event.clientY - box.top };
      setDragging(true);
    }}
    onPointerMove={(event) => {
      const active = drag.current;
      if (!active || active.pointerId !== event.pointerId) return;
      active.position = relativePosition(event.currentTarget, event.clientX - active.offsetX, event.clientY - active.offsetY);
      setPosition(active.position);
    }}
    onLostPointerCapture={(event) => {
      const active = drag.current;
      if (!active || active.pointerId !== event.pointerId) return;
      if (active.position) savePosition(active.position);
      drag.current = undefined;
      setDragging(false);
    }}
    onKeyDown={(event) => {
      const direction = KEY_DIRECTIONS[event.key as keyof typeof KEY_DIRECTIONS];
      if (!direction) return;
      event.preventDefault();
      const marker = event.currentTarget;
      const box = marker.getBoundingClientRect();
      const distance = event.shiftKey ? 24 : 6;
      const next = relativePosition(marker, box.left + direction[0] * distance, box.top + direction[1] * distance);
      setPosition(next);
      savePosition(next);
    }}>
    <canvas ref={canvas} aria-hidden="true"/>
    <span aria-hidden="true">{t('labAxes')}</span>
  </div>;
}
