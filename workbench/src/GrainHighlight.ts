import { BufferGeometry, Color, Float32BufferAttribute } from 'three';

export const GRAIN_FOCUS_COLOR = '#ffd36e';

/** Each entry is the volume owner of one rendered triangle, including triangles split from a quad. */
export function colorGrains(geometry: BufferGeometry, groups: (string | null)[], palette: ReadonlyMap<string, string>,
  colored: boolean, selected: string | null, base: string, unassigned: string) {
  if (!colored && !selected) return;
  const previous = geometry.userData.grainStyle;
  if (previous && previous.selected === selected && previous.colored === colored && previous.base === base) return;
  geometry.userData.grainStyle = { selected, colored, base };
  const n = groups.length * 3;
  const attr = geometry.getAttribute('color') ?? new Float32BufferAttribute(new Float32Array(n * 3), 3);
  const colors = new Map<string | null, Color>();
  groups.forEach((group, i) => {
    let c = colors.get(group);
    if (!c) {
      c = new Color(selected && group === selected ? GRAIN_FOCUS_COLOR : colored ? palette.get(group ?? '') ?? unassigned : base);
      if (selected && group !== selected) c.multiplyScalar(.48);
      colors.set(group, c);
    }
    for (let j = 0; j < 3; j++) attr.setXYZ(3 * i + j, c.r, c.g, c.b);
  });
  geometry.setAttribute('color', attr);
  attr.needsUpdate = true;
}
