import { Camera, Group, Mesh, Plane, Raycaster, Vector3, Matrix4, type Intersection } from 'three';
import type { Point, Preview } from './api';
import { facetTriangles } from './MeshSection';

const AXES = [new Vector3(1, 0, 0), new Vector3(0, 1, 0), new Vector3(0, 0, 1)];
const AXIS_COLORS = ['#ff887d', '#a8e787', '#9ad9ff'];
const AXIS_LABELS = ['X', 'Y', 'Z'];
const LAB_WIDTH = 86;
const LAB_HEIGHT = 80;
const SAMPLES_PER_GRAIN = 24;

export type GrainAnchor = { group: string; point: Vector3; cut: boolean };

export function crystalBasis([phi1, phi, phi2]: [number, number, number]) {
  // Active crystal-to-laboratory rotation, as in the FEM input.
  const rotation = new Matrix4().makeRotationZ(phi1)
    .multiply(new Matrix4().makeRotationX(phi))
    .multiply(new Matrix4().makeRotationZ(phi2));
  return AXES.map((axis) => axis.clone().transformDirection(rotation));
}

function grainMarkers(data: Preview) {
  const samples = new Map<string, Vector3[]>();
  const orientations = new Map(Object.entries(data.grain_orientations ?? {}));
  for (const surface of data.surface) {
    surface.volume_groups?.forEach((group, i) => {
      if (group === null || !orientations.has(group)) return;
      const points = surface.facets[i];
      const [a, b, c] = facetTriangles(points)[0].map((index) => points[index]);
      const point = new Vector3((a[0] + b[0] + c[0]) / 3, (a[1] + b[1] + c[1]) / 3, (a[2] + b[2] + c[2]) / 3);
      if (!samples.has(group)) samples.set(group, []);
      samples.get(group)!.push(point);
    });
  }
  for (const [group, points] of samples) {
    const count = Math.min(points.length, SAMPLES_PER_GRAIN);
    samples.set(group, Array.from({ length: count }, (_, i) => points[Math.floor((i + 0.5) * points.length / count)]));
  }
  return samples;
}

function drawTriad(ctx: CanvasRenderingContext2D, x: number, y: number, axes: Vector3[],
  camera: Camera, length: number, suffix: string, emphasized = false) {
  ctx.lineCap = 'round';
  ctx.lineJoin = 'round';
  ctx.font = emphasized ? '700 14px system-ui, sans-serif' : '600 11px system-ui, sans-serif';
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';

  axes.forEach((axis, i) => {
    const view = axis.clone().transformDirection(camera.matrixWorldInverse);
    const dx = view.x * length;
    const dy = -view.y * length;
    const projectedLength = Math.hypot(dx, dy);
    const label = AXIS_LABELS[i] + suffix;
    const color = AXIS_COLORS[i];
    let labelX = x + dx;
    let labelY = y + dy;
    ctx.beginPath();
    if (projectedLength >= 6) {
      const ux = dx / projectedLength;
      const uy = dy / projectedLength;
      ctx.moveTo(x, y);
      ctx.lineTo(x + dx, y + dy);
      ctx.moveTo(x + dx - ux * 6 - uy * 3, y + dy - uy * 6 + ux * 3);
      ctx.lineTo(x + dx, y + dy);
      ctx.lineTo(x + dx - ux * 6 + uy * 3, y + dy - uy * 6 - ux * 3);
      labelX += ux * 10;
      labelY += uy * 10;
    } else {
      // An axis parallel to the viewing direction projects to the origin.
      ctx.arc(x, y, 3.5, 0, 2 * Math.PI);
      labelX = x + 12;
      labelY = y - 10;
    }
    ctx.strokeStyle = '#101a23';
    ctx.lineWidth = emphasized ? 7 : 5;
    ctx.stroke();
    ctx.strokeStyle = color;
    ctx.lineWidth = emphasized ? 3.5 : 2;
    ctx.stroke();
    ctx.lineWidth = 3.5;
    ctx.strokeStyle = '#101a23';
    ctx.strokeText(label, labelX, labelY);
    ctx.fillStyle = color;
    ctx.fillText(label, labelX, labelY);
  });
}

export function createAxesOverlay(data: Preview, model: Group, faces: Mesh[],
  grainCanvas: HTMLCanvasElement, labCanvas: HTMLCanvasElement) {
  const grainContext = grainCanvas.getContext('2d');
  const labContext = labCanvas.getContext('2d');
  const markers = grainMarkers(data);
  const bases = Object.entries(data.grain_orientations ?? {}).map(([group, angles]) => ({ group, axes: crystalBasis(angles) }));
  const ray = new Raycaster();
  const direction = new Vector3();
  const hits: Intersection[] = [];
  let width = 0;
  let height = 0;

  function resize(w: number, h: number, ratio: number) {
    width = w;
    height = h;
    for (const [ctx, w, h] of [[grainContext, width, height], [labContext, LAB_WIDTH, LAB_HEIGHT]] as const) {
      if (!ctx) continue;
      ctx.canvas.width = Math.round(w * ratio);
      ctx.canvas.height = Math.round(h * ratio);
      ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    }
  }

  function draw(camera: Camera, showCrystalAxes: boolean, selected: string | null, clicked: GrainAnchor | null, plane?: Plane, cap?: Mesh, cutSamples?: ReadonlyMap<string, Point[]>) {
    if (labContext) {
      labContext.clearRect(0, 0, LAB_WIDTH, LAB_HEIGHT);
      drawTriad(labContext, LAB_WIDTH / 2, LAB_HEIGHT / 2, AXES, camera, 24, '');
    }
    if (!grainContext || !width || !height) return;
    grainContext.clearRect(0, 0, width, height);
    const occluders = cap?.visible ? [cap, ...faces] : faces;
    const ordered = selected ? [...bases.filter(b => b.group !== selected), ...bases.filter(b => b.group === selected)] : bases;
    for (const { group, axes } of ordered) {
      const emphasized = group === selected;
      if (!showCrystalAxes && !emphasized) continue;
      const points = [...(cutSamples?.get(group)?.map((point) => new Vector3(...point)) ?? []), ...(markers.get(group) ?? [])];
      const candidates = points.map((point) => {
        const world = point.clone().applyMatrix4(model.matrixWorld);
        const ndc = world.clone().project(camera);
        return { world, ndc };
      }).filter(({ world, ndc }) => Math.abs(ndc.x) < 1 && Math.abs(ndc.y) < 1 && Math.abs(ndc.z) <= 1
        && (!plane || plane.distanceToPoint(world) >= -1e-6));
      const center = candidates.reduce((sum, { ndc }) => sum.add(ndc), new Vector3()).divideScalar(Math.max(1, candidates.length));
      candidates.sort((a, b) => a.ndc.distanceToSquared(center) - b.ndc.distanceToSquared(center));
      if (emphasized && clicked?.group === group) {
        const world = clicked.point.clone().applyMatrix4(model.matrixWorld);
        const ndc = world.clone().project(camera);
        const visibleSide = !plane || plane.distanceToPoint(world) >= -1e-6;
        const onCap = !clicked.cut || plane && Math.abs(plane.distanceToPoint(world)) < 1e-6;
        if (visibleSide && onCap && Math.abs(ndc.x) < 1 && Math.abs(ndc.y) < 1 && Math.abs(ndc.z) <= 1)
          candidates.unshift({ world, ndc });
      }
      const anchor = candidates.find(({ world }) => {
        direction.subVectors(world, camera.position);
        ray.far = direction.length() - 0.0001;
        ray.set(camera.position, direction.normalize());
        hits.length = 0;
        return !occluders.some((face) => {
          ray.intersectObject(face, false, hits);
          return hits.some((hit) => !plane || plane.distanceToPoint(hit.point) >= -1e-6);
        });
      });
      if (anchor) {
        const x = (1 + anchor.ndc.x) * width / 2;
        const y = (1 - anchor.ndc.y) * height / 2;
        grainContext.save();
        if (emphasized) {
          grainContext.beginPath();
          grainContext.arc(x, y, 13, 0, Math.PI * 2);
          grainContext.fillStyle = '#17232ee0';
          grainContext.fill();
          grainContext.strokeStyle = '#ffe29a';
          grainContext.lineWidth = 2.5;
          grainContext.stroke();
        } else if (selected) grainContext.globalAlpha = .38;
        drawTriad(grainContext, x, y, axes, camera, emphasized ? 49 : 31, 'c', emphasized);
        grainContext.restore();
      }
    }
  }

  return { resize, draw };
}
