import type { Amplitude } from './api';

export type CurveChange = { name: string; previousName?: string };

export function sumTerms(curve: unknown): string[] {
  if (curve && typeof curve === 'object' && 'type' in curve && curve.type === 'sum'
    && 'curves' in curve && Array.isArray(curve.curves)) {
    return curve.curves.filter((term): term is string => typeof term === 'string');
  }
  return [];
}

export function dependsOn(curves: Record<string, Amplitude>, name: string, target: string) {
  const pending = [name];
  const visited = new Set<string>();
  while (pending.length) {
    const next = pending.pop()!;
    if (next === target) return true;
    if (visited.has(next)) continue;
    visited.add(next);
    if (Object.hasOwn(curves, next)) pending.push(...sumTerms(curves[next]));
  }
  return false;
}

export function updateCurve<Value>(curves: Record<string, Value>, change: CurveChange, value: Value) {
  const { name, previousName } = change;
  if (previousName === undefined || name === previousName) return { ...curves, [name]: value };
  return Object.fromEntries(Object.entries(curves).map(([key, curve]) => {
    if (key === previousName) return [name, value];
    const terms = sumTerms(curve);
    return [key, terms.includes(previousName) ? {
      ...curve, curves: terms.map((term) => term === previousName ? name : term),
    } as Value : curve];
  }));
}

export function updateCurveReference<Condition>(condition: Condition, { name, previousName }: CurveChange): Condition {
  if (previousName === undefined || name === previousName || condition === null || typeof condition !== 'object'
    || !('amplitude' in condition) || condition.amplitude !== previousName) return condition;
  return { ...condition, amplitude: name };
}
