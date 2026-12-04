import { Vector2, Vector3, type Camera, type Group, type Plane } from 'three';
import type { Point, Preview } from './api';
import type { SectionMesh } from './MeshSection';
import type { SectionCut } from './SectionScene';

export type RulerPoints = [Point] | [Point, Point];
const SNAP_PIXELS = 14;
const CLIP_TOLERANCE = 1e-6;
const ACCENT = '#f5b667';

function surfaceNodes(surface: Preview['surface']) {
  const points = new Map<string, Point>();
  for (const { facets } of surface) {
    for (const facet of facets) {
      for (const point of facet) points.set(point.join(','), point);
    }
  }
  return [...points.values()];
}

function sectionNodeMask(mesh: SectionMesh) {
  const used = new Uint8Array(mesh.coordinates.length / 3);
  for (let cell = 0; cell < mesh.elements.length; cell += 9) {
    for (let corner = 0; corner < 8; corner++) used[mesh.elements[cell + corner]] = 1;
  }
  return used;
}

export function createMeshRuler(canvas: HTMLCanvasElement, model: Group, surface: Preview['surface']) {
  const context = canvas.getContext('2d');
  const world = new Vector3();
  const projected = new Vector3();
  const ray = new Vector2();
  let width = 0;
  let height = 0;
  let nodes: Point[] | undefined;
  const usedByMesh = new WeakMap<SectionMesh, Uint8Array>();

  function resize(w: number, h: number, ratio: number) {
    width = w;
    height = h;
    canvas.width = Math.round(w * ratio);
    canvas.height = Math.round(h * ratio);
    context?.setTransform(ratio, 0, 0, ratio, 0, 0);
  }

  function project(point: Point, camera: Camera) {
    world.fromArray(point).applyMatrix4(model.matrixWorld);
    return projected.copy(world).project(camera);
  }

  function pick(x: number, y: number, camera: Camera, plane: Plane | undefined, section: SectionCut | null,
    isVisible: (position: Vector3, cursor: Vector2) => boolean): Point | undefined {
    nodes ??= surfaceNodes(surface);
    const hits: { point: Point; gap2: number; depth: number }[] = [];
    function consider(point: Point) {
      const { x: px, y: py, z } = project(point, camera);
      if (z < -1 || z > 1 || plane && plane.distanceToPoint(world) < -CLIP_TOLERANCE) return;
      const gap2 = ((px + 1) * width / 2 - x) ** 2 + ((1 - py) * height / 2 - y) ** 2;
      if (gap2 <= SNAP_PIXELS ** 2) hits.push({ point, gap2, depth: z });
    }
    nodes.forEach(consider);
    if (section) {
      const { mesh, axis, position } = section;
      const { coordinates } = mesh;
      const tolerance = CLIP_TOLERANCE / model.scale.x;
      let used = usedByMesh.get(mesh);
      if (!used) {
        used = sectionNodeMask(mesh);
        usedByMesh.set(mesh, used);
      }
      for (let index = 0; index < used.length; index++) {
        const offset = index * 3;
        if (used[index] && Math.abs(coordinates[offset + axis] - position) <= tolerance) {
          consider([coordinates[offset], coordinates[offset + 1], coordinates[offset + 2]]);
        }
      }
    }
    hits.sort((a, b) => a.gap2 - b.gap2 || a.depth - b.depth);
    return hits.find(({ point }) => {
      const cursor = project(point, camera);
      return isVisible(world, ray.set(cursor.x, cursor.y));
    })?.point;
  }

  function draw(camera: Camera, points: RulerPoints | undefined) {
    if (!context) return;
    context.clearRect(0, 0, width, height);
    if (!points) return;
    const locations = points.map((point) => {
      const { x, y, z } = project(point, camera);
      return z >= -1 && z <= 1 ? { x: (x + 1) * width / 2, y: (1 - y) * height / 2 } : undefined;
    });
    const [a, b] = locations;
    if (a && b) {
      context.beginPath();
      context.moveTo(a.x, a.y);
      context.lineTo(b.x, b.y);
      context.lineWidth = 4;
      context.strokeStyle = '#172731';
      context.stroke();
      context.lineWidth = 2;
      context.strokeStyle = ACCENT;
      context.stroke();
    }
    locations.forEach((location, index) => {
      if (!location) return;
      const { x, y } = location;
      context.beginPath();
      context.arc(x, y, 4, 0, Math.PI * 2);
      context.strokeStyle = '#172731';
      context.lineWidth = 3;
      context.stroke();
      context.fillStyle = ACCENT;
      context.fill();
      context.font = 'bold 12px system-ui, sans-serif';
      context.strokeText(index === 0 ? 'A' : 'B', x + 7, y - 6);
      context.fillText(index === 0 ? 'A' : 'B', x + 7, y - 6);
    });
  }

  return { resize, pick, draw };
}
