import * as THREE from 'three';
import { LineSegmentsGeometry } from 'three/addons/lines/LineSegmentsGeometry.js';
import type { Boundary, Point } from './api';

type Marker = { entity: number; position: Point; outward: Point | null; max_length: number | null };
export type BoundaryMarkers = Record<string, Marker[]>;

type Glyph = { start: number; end: number; position: Point; curved: boolean };
const AXES = ['x', 'y', 'z'] as const;
export const BOUNDARY_COLORS = { fixed: '#ffda76', displacement: '#86f5ff', pressure: '#ff9dd9', periodic: '#bcadff' };

export function boundaryGeometry(conditions: Boundary[], markers: BoundaryMarkers, defaultLength: number, dimension: number, bounds?: number[]) {
  const vertices: number[] = [];
  const colors: number[] = [];
  const glyphs: Glyph[] = [];
  const sites = new Map<string, { marker: Marker; conditions: Boundary[] }>();
  const palette = Object.fromEntries(Object.entries(BOUNDARY_COLORS).map(([name, color]) => [name, new THREE.Color(color)]));
  const basis = AXES.map((_, i) => new THREE.Vector3().setComponent(i, 1));

  function line(a: THREE.Vector3, b: THREE.Vector3, color: THREE.Color) {
    vertices.push(...a.toArray(), ...b.toArray());
    colors.push(color.r, color.g, color.b, color.r, color.g, color.b);
  }

  function arrow(anchor: THREE.Vector3, direction: THREE.Vector3, normal: THREE.Vector3, color: THREE.Color, length: number) {
    direction.normalize();
    const inward = direction.dot(normal) < -1e-8;
    const start = anchor.clone().addScaledVector(direction, inward ? -length : 0);
    const end = start.clone().addScaledVector(direction, length);
    const wing = new THREE.Vector3().crossVectors(direction, basis[Math.abs(direction.z) < .9 ? 2 : 1]);
    wing.setLength(length * .19);
    const neck = end.clone().addScaledVector(direction, -length * .26);
    line(start, end, color);
    line(end, neck.clone().add(wing), color);
    line(end, neck.clone().sub(wing), color);
  }

  function bar(anchor: THREE.Vector3, axis: number, color: THREE.Color, length: number) {
    const start = anchor.clone().addScaledVector(basis[axis], -length * .23);
    const end = anchor.clone().addScaledVector(basis[axis], length * .23);
    const tick = basis[(axis + 1) % dimension].clone().multiplyScalar(length * .11);
    line(start, end, color);
    line(start.clone().sub(tick), start.clone().add(tick), color);
    line(end.clone().sub(tick), end.clone().add(tick), color);
  }

  if (bounds?.length === 6 && conditions.some(({ kind }) => kind === 'periodic')) {
    // Trace the sides paired by FEM, including when the MSH has no named exterior groups.
    for (let mask = 0; mask < 1 << dimension; mask++) {
      const a = new THREE.Vector3(...AXES.map((_, i) => bounds[i + ((mask & (1 << i)) ? 3 : 0)]) as Point);
      for (let axis = 0; axis < dimension; axis++) {
        if (mask & (1 << axis)) continue;
        const b = a.clone().setComponent(axis, bounds[3 + axis]);
        const start = vertices.length / 3;
        line(a, b, palette.periodic);
        glyphs.push({ start, end: start + 2, position: a.clone().lerp(b, 0.5).toArray(), curved: false });
      }
    }
  }
  for (const condition of conditions) {
    if (!condition.group) continue;
    for (const marker of markers[condition.group] ?? []) {
      const key = `${marker.entity}:${marker.position.join(',')}`;
      if (!sites.has(key)) sites.set(key, { marker, conditions: [] });
      sites.get(key)!.conditions.push(condition);
    }
  }
  for (const { marker: { position, outward, max_length }, conditions } of sites.values()) {
    const length = Math.min(defaultLength, max_length ?? defaultLength);
    const normal = new THREE.Vector3(...(outward ?? [0, 0, 0]));
    const anchor = new THREE.Vector3(...position).addScaledVector(normal, length * .16);
    if (dimension === 2) anchor.z += length * .08;
    const values = new THREE.Vector3();
    const fixed = new Set<number>();
    let pressure: number | undefined;
    for (const condition of conditions) {
      if (condition.kind === 'pressure' && typeof condition.value === 'number') {
        pressure = (pressure ?? 0) + condition.value;
      } else if (condition.kind === 'dirichlet') {
        const profile = condition.coordinate_scale;
        const factor = profile ? (position[AXES.indexOf(profile.axis)] - (profile.origin ?? 0)) / profile.length : 1;
        for (const [index, axis] of AXES.slice(0, dimension).entries()) {
          if (!condition.fix?.includes(axis)) continue;
          const value = Array.isArray(condition.value) ? condition.value[index] : condition.value ?? 0;
          if (value === 0) fixed.add(index);
          else if (Number.isFinite(value * factor)) values.setComponent(index, value * factor);
        }
      }
    }
    const start = vertices.length / 3;
    for (const axis of fixed) bar(anchor, axis, palette.fixed, length);
    if (values.lengthSq()) arrow(anchor, values, normal, palette.displacement, length);
    if (pressure !== undefined) {
      if (!values.lengthSq() && outward && pressure !== 0) {
        arrow(anchor, normal.clone().multiplyScalar(-Math.sign(pressure)), normal, palette.pressure, length);
      } else {
        const offset = normal.clone().multiplyScalar(length * .25);
        bar(anchor.clone().add(offset), 0, palette.pressure, length);
      }
    }
    if (vertices.length / 3 > start) glyphs.push({ start, end: vertices.length / 3, position, curved: max_length != null });
  }
  const geometry = new LineSegmentsGeometry();
  const positions = new Float32Array(vertices);
  const colorValues = new Float32Array(colors);
  geometry.setPositions(positions.slice());
  geometry.setColors(colorValues.slice());
  const positionBuffer = (geometry.getAttribute('instanceStart') as THREE.InterleavedBufferAttribute).data;
  const colorBuffer = (geometry.getAttribute('instanceColorStart') as THREE.InterleavedBufferAttribute).data;
  const canOverlap = glyphs.some(({ curved }) => curved);
  if (canOverlap) {
    positionBuffer.setUsage(THREE.DynamicDrawUsage);
    colorBuffer.setUsage(THREE.DynamicDrawUsage);
  }
  const transform = new THREE.Matrix4();
  const point = new THREE.Vector3();

  function updateView(camera: THREE.Camera, model: THREE.Object3D, plane: THREE.Plane | undefined, width: number, height: number) {
    if (!canOverlap || !width || !height) return;
    camera.updateMatrixWorld();
    model.updateWorldMatrix(true, false);
    transform.multiplyMatrices(camera.projectionMatrix, camera.matrixWorldInverse).multiply(model.matrixWorld);
    const candidates = [];
    for (const glyph of glyphs) {
      if (plane && plane.distanceToPoint(point.fromArray(glyph.position).applyMatrix4(model.matrixWorld)) < -1e-6) continue;
      const bounds = { minX: Infinity, minY: Infinity, maxX: -Infinity, maxY: -Infinity, depth: Infinity };
      for (let i = glyph.start; i < glyph.end; i++) {
        point.fromArray(positions, i * 3).applyMatrix4(transform);
        bounds.minX = Math.min(bounds.minX, point.x);
        bounds.minY = Math.min(bounds.minY, point.y);
        bounds.maxX = Math.max(bounds.maxX, point.x);
        bounds.maxY = Math.max(bounds.maxY, point.y);
        bounds.depth = Math.min(bounds.depth, point.z);
      }
      if (bounds.minX > 1 || bounds.maxX < -1 || bounds.minY > 1 || bounds.maxY < -1 || bounds.depth > 1) continue;
      candidates.push({ ...bounds, glyph });
    }
    // Keep planar glyphs, then draw the closest curved glyphs that fit in the view.
    candidates.sort((a, b) => Number(a.glyph.curved) - Number(b.glyph.curved) || a.depth - b.depth);
    const visible: typeof candidates = [];
    let count = 0;
    const marginX = 8 / width;
    const marginY = 8 / height;
    for (const candidate of candidates) {
      const { glyph, minX, minY, maxX, maxY } = candidate;
      if (glyph.curved && visible.some((box) => minX <= box.maxX + marginX && maxX + marginX >= box.minX
        && minY <= box.maxY + marginY && maxY + marginY >= box.minY)) continue;
      visible.push(candidate);
      const start = glyph.start * 3, end = glyph.end * 3;
      positionBuffer.array.set(positions.subarray(start, end), count);
      colorBuffer.array.set(colorValues.subarray(start, end), count);
      count += end - start;
    }
    geometry.instanceCount = count / 6;
    positionBuffer.needsUpdate = true;
    colorBuffer.needsUpdate = true;
  }

  return { geometry, updateView };
}
