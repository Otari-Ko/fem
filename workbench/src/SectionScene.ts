import * as THREE from 'three';
import { colorGrains } from './GrainHighlight';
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
  let colored = false;
  let selection: string | null = null;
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
    cap.userData.grains = frame.regions.map(region => mesh.groups[region]);
    cap.geometry.dispose();
    cap.geometry = new THREE.BufferGeometry();
    cap.geometry.setAttribute('position', new THREE.Float32BufferAttribute(frame.vertices, 3));
    colorGrains(cap.geometry, cap.userData.grains, palette, colored, selection, '#91afbe', unassigned);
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

  function highlight(showColors: boolean, selected: string | null) {
    colored = showColors;
    selection = selected;
    if (cap.userData.grains) colorGrains(cap.geometry, cap.userData.grains, palette, colored, selected, '#91afbe', unassigned);
    const vertexColors = colored || !!selected;
    if (material.vertexColors !== vertexColors) {
      material.vertexColors = vertexColors;
      material.color.set(vertexColors ? '#ffffff' : '#91afbe');
      material.needsUpdate = true;
    }
  }

  return {
    cap, update, highlight,
    get plane() { return enabled ? plane : undefined; },
    get currentCut() { return cap.visible ? currentCut : null; },
    get samples() { return samples; },
  };
}
