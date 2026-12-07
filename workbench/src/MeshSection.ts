import type { Point } from './api';

export type SectionAxis = 0 | 1 | 2;
export type SectionPayload = {
  coordinates: string;
  elements: string;
  tetrahedra?: number;
  groups: (string | null)[];
  bounds: [number, number, number, number, number, number];
};
export type SectionMesh = Omit<SectionPayload, 'coordinates' | 'elements'> & {
  coordinates: Float64Array;
  elements: Uint32Array;
};

const HEX_FACES = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]];
const DIAGONAL_02 = [[0, 1, 2], [0, 2, 3]] as const;
const DIAGONAL_13 = [[0, 1, 3], [1, 2, 3]] as const;
const TRIANGLE = [[0, 1, 2]] as const;
const TET_FACES = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
const MARKERS_PER_GRAIN = 24;

function packedBuffer(encoded: string): ArrayBuffer {
  const raw = atob(encoded);
  const bytes = new Uint8Array(raw.length);
  for (let index = 0; index < raw.length; index++) bytes[index] = raw.charCodeAt(index);
  return bytes.buffer;
}

export function decodeSectionMesh(payload: SectionPayload): SectionMesh {
  return {
    groups: payload.groups,
    bounds: payload.bounds,
    coordinates: new Float64Array(packedBuffer(payload.coordinates)),
    elements: new Uint32Array(packedBuffer(payload.elements)),
    tetrahedra: payload.tetrahedra ?? 0,
  };
}

function before(a: Point, b: Point) {
  return a[0] < b[0] || a[0] === b[0] && (a[1] < b[1] || a[1] === b[1] && a[2] < b[2]);
}

export function facetTriangles(points: Point[]) {
  if (points.length === 3) return TRIANGLE;
  // Both elements incident to a warped face must split its quad the same way.
  let first = 0;
  for (let i = 1; i < 4; i++) if (before(points[i], points[first])) first = i;
  return first % 2 === 0 ? DIAGONAL_02 : DIAGONAL_13;
}

export function prepareSection(mesh: SectionMesh, axis: SectionAxis) {
  const { coordinates, elements } = mesh;
  const tetCount = mesh.tetrahedra ?? 0;
  const hexCount = (elements.length - 5 * tetCount) / 9;
  const count = hexCount + tetCount;
  const lower = new Float64Array(count);
  const upper = new Float64Array(count);
  for (let cell = 0; cell < count; cell++) {
    const nodeCount = cell < hexCount ? 8 : 4;
    const first = cell < hexCount ? cell * 9 : hexCount * 9 + (cell - hexCount) * 5;
    let min = Infinity;
    let max = -Infinity;
    for (let corner = 0; corner < nodeCount; corner++) {
      const position = coordinates[3 * elements[first + corner] + axis];
      min = Math.min(min, position);
      max = Math.max(max, position);
    }
    lower[cell] = min;
    upper[cell] = max;
  }
  const u = (axis + 1) % 3;
  const v = (axis + 2) % 3;
  const start = mesh.bounds[axis];
  const end = mesh.bounds[axis + 3];
  const tolerance = Math.max((end - start) * 1e-10, 8 * Number.EPSILON * Math.max(Math.abs(start), Math.abs(end)));

  return (position: number) => {
    const vertices: number[] = [];
    const edges: number[] = [];
    const regions: number[] = [];
    const samples = new Map<number, Point[]>();
    const belowPlane = position - tolerance;
    function crossing(a: Point, b: Point): Point {
      const fraction = Math.abs(a[axis] - position) <= tolerance ? 0
        : Math.abs(b[axis] - position) <= tolerance ? 1
        : (position - a[axis]) / (b[axis] - a[axis]);
      const point: Point = [0, 0, 0];
      point[axis] = position;
      point[u] = a[u] + (b[u] - a[u]) * fraction;
      point[v] = a[v] + (b[v] - a[v]) * fraction;
      return point;
    }

    for (let cell = 0; cell < count; cell++) {
      // On an existing layer the kept side supplies its face exactly once.
      if (lower[cell] >= belowPlane || upper[cell] < belowPlane) continue;
      const nodeCount = cell < hexCount ? 8 : 4;
      const first = cell < hexCount ? cell * 9 : hexCount * 9 + (cell - hexCount) * 5;
      const region = elements[first + nodeCount];
      const corners: Point[] = [];
      const center: Point = [0, 0, 0];
      for (let i = 0; i < nodeCount; i++) {
        const index = 3 * elements[first + i];
        const point: Point = [coordinates[index], coordinates[index + 1], coordinates[index + 2]];
        corners.push(point);
        for (let k = 0; k < 3; k++) center[k] += point[k] / nodeCount;
      }

      let sample: Point | undefined;
      function triangle(a: Point, b: Point, c: Point) {
        const area = (b[u] - a[u]) * (c[v] - a[v]) - (c[u] - a[u]) * (b[v] - a[v]);
        if (area === 0) return;
        if (area > 0) vertices.push(...a, ...b, ...c);
        else vertices.push(...a, ...c, ...b);
        regions.push(region);
        sample ??= [(a[0] + b[0] + c[0]) / 3, (a[1] + b[1] + c[1]) / 3, (a[2] + b[2] + c[2]) / 3];
      }

      // Triangulated faces form a tetrahedral fan around the cell center.
      for (const face of nodeCount === 8 ? HEX_FACES : TET_FACES) {
        const quad = face.map((index) => corners[index]);
        for (const indices of facetTriangles(quad)) {
          const facePoints = indices.map((index) => quad[index]);
          const crossings: Point[] = [];
          for (let i = 0; i < 3; i++) {
            const a = facePoints[i];
            const b = facePoints[(i + 1) % 3];
            if ((a[axis] < belowPlane) !== (b[axis] < belowPlane)) crossings.push(crossing(a, b));
          }
          if (crossings.length === 2) edges.push(...crossings[0], ...crossings[1]);

          const below: Point[] = [];
          const above: Point[] = [];
          for (const point of [...facePoints, center]) (point[axis] < belowPlane ? below : above).push(point);
          if (!below.length || !above.length) continue;
          if (below.length === 2) {
            const a = crossing(below[0], above[0]);
            const b = crossing(below[0], above[1]);
            const c = crossing(below[1], above[1]);
            const d = crossing(below[1], above[0]);
            triangle(a, b, c);
            triangle(a, c, d);
          } else {
            const [single, others] = below.length === 1 ? [below[0], above] : [above[0], below];
            triangle(crossing(single, others[0]), crossing(single, others[1]), crossing(single, others[2]));
          }
        }
      }
      if (sample) {
        if (!samples.has(region)) samples.set(region, []);
        samples.get(region)!.push(sample);
      }
    }
    for (const [region, points] of samples) {
      if (points.length > MARKERS_PER_GRAIN) {
        samples.set(region, Array.from({ length: MARKERS_PER_GRAIN }, (_, index) =>
          points[Math.floor((index + 0.5) * points.length / MARKERS_PER_GRAIN)]));
      }
    }
    return { vertices, edges, regions, samples };
  };
}
