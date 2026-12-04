import * as THREE from 'three';
import type { Point } from './api';
import { prepareSection, type SectionAxis, type SectionMesh } from './MeshSection';

export type SectionCut = { mesh: SectionMesh; axis: SectionAxis; position: number };

export function createSectionScene(model: THREE.Group, exterior: THREE.Material[], palette: Map<string, string>,
  unassigned: string) {
  const plane = new THREE.Plane();
  const clippingPlanes = [plane];
  const material = new THREE.MeshBasicMaterial({ color: '#91afbe', side: THREE.DoubleSide,
    polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 });
  const cap = new THREE.Mesh(new THREE.BufferGeometry(), material);
  const outlines = new THREE.LineSegments(new THREE.BufferGeometry(),
    new THREE.LineBasicMaterial({ color: '#253944', transparent: true, opacity: .46 }));
  cap.add(outlines);
  cap.visible = false;
  model.add(cap);
  let prepared: { mesh: SectionMesh; axis: SectionAxis; cut: ReturnType<typeof prepareSection> } | undefined;
  let samples = new Map<string, Point[]>();
  let enabled = false;
  let currentCut: SectionCut | null = null;

  function update(settings: SectionCut | null) {
    currentCut = settings;
    if (enabled !== (settings !== null)) {
      enabled = settings !== null;
      exterior.forEach((face) => { face.clippingPlanes = enabled ? clippingPlanes : null; });
    }
    if (!settings) {
      cap.visible = false;
      samples.clear();
      return;
    }
    const { mesh, axis, position } = settings;
    plane.normal.set(0, 0, 0).setComponent(axis, -1);
    plane.constant = position * model.scale.x + model.position.getComponent(axis);
    if (prepared?.mesh !== mesh || prepared.axis !== axis) {
      prepared = { mesh, axis, cut: prepareSection(mesh, axis) };
    }
    const frame = prepared.cut(position);
    const colors = mesh.groups.map((group) => new THREE.Color((group && palette.get(group)) || unassigned));
    const vertexColors = new Float32Array(frame.vertices.length);
    for (const [triangle, region] of frame.regions.entries()) {
      const { r, g, b } = colors[region];
      for (let vertex = 0; vertex < 3; vertex++) {
        const index = triangle * 9 + vertex * 3;
        vertexColors[index] = r;
        vertexColors[index + 1] = g;
        vertexColors[index + 2] = b;
      }
    }
    cap.geometry.dispose();
    cap.geometry = new THREE.BufferGeometry();
    cap.geometry.setAttribute('position', new THREE.Float32BufferAttribute(frame.vertices, 3));
    cap.geometry.setAttribute('color', new THREE.BufferAttribute(vertexColors, 3));
    outlines.geometry.dispose();
    outlines.geometry = new THREE.BufferGeometry();
    outlines.geometry.setAttribute('position', new THREE.Float32BufferAttribute(frame.edges, 3));
    samples = new Map();
    for (const [region, points] of frame.samples) {
      const group = mesh.groups[region];
      if (group !== null) samples.set(group, points);
    }
    cap.visible = frame.vertices.length > 0;
  }

  function highlight(colored: boolean) {
    if (material.vertexColors === colored) return;
    material.vertexColors = colored;
    material.color.set(colored ? '#ffffff' : '#91afbe');
    material.needsUpdate = true;
  }

  return {
    cap, update, highlight,
    get plane() { return enabled ? plane : undefined; },
    get currentCut() { return cap.visible ? currentCut : null; },
    get samples() { return samples; },
  };
}
