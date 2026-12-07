import type { Boundary } from './api';

export function boundaryRows(entries: Boundary[]) {
  type Row = { indices: number[]; groups: string[]; condition: Boundary };
  const rows: Row[] = [];
  const tagged = new Map<string, Row[]>();
  entries.forEach((condition, index) => {
    if (condition?.kind === 'periodic') {
      rows.push({ indices: [index], groups: [], condition });
      return;
    }
    if (!condition || typeof condition.group !== 'string') return;
    const { group, _workbench_group, ...law } = condition;
    const key = _workbench_group && `${_workbench_group}:${JSON.stringify(law, (_, value: unknown) =>
      value && typeof value === 'object' && !Array.isArray(value)
        ? Object.fromEntries(Object.entries(value).sort(([a], [b]) => a.localeCompare(b))) : value)}`;
    const candidates = key ? tagged.get(key) ?? [] : [];
    const existing = candidates.find(({ groups }) => !groups.includes(group));
    if (existing) {
      existing.indices.push(index);
      existing.groups.push(group);
      return;
    }
    const row = { indices: [index], groups: [group], condition };
    rows.push(row);
    if (key) tagged.set(key, [...candidates, row]);
  });
  return rows;
}
