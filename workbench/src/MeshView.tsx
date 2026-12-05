import { useEffect, useMemo, useRef, useState } from 'react';
import { Box, ChevronRight, Maximize, MousePointer2, Ruler, ScanLine, X } from 'lucide-react';
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { LineMaterial } from 'three/addons/lines/LineMaterial.js';
import { LineSegments2 } from 'three/addons/lines/LineSegments2.js';
import { api, type Boundary, type Preview } from './api';
import { BOUNDARY_COLORS, boundaryGeometry, type BoundaryMarkers } from './BoundaryGlyphs';
import { colorGrains } from './GrainHighlight';
import { createAxesOverlay, type GrainAnchor } from './CrystalAxes';
import LaboratoryAxes from './LaboratoryAxes';
import { createMeshRuler, type RulerPoints } from './MeshRuler';
import { decodeSectionMesh, facetTriangles, type SectionAxis, type SectionMesh, type SectionPayload } from './MeshSection';
import { createSectionScene, type SectionCut } from './SectionScene';
import { useLanguage } from './language';

const PALETTE = ['#7aa7bb', '#7292a1', '#5a839b', '#a8c1ca', '#648eaa', '#829aab'];
const GRAIN_PALETTE = ['#379bd6', '#d975c4', '#61b763', '#e7aa56', '#9c88df', '#ec726a', '#45b9ab', '#c4bf5b'];
const UNASSIGNED_COLOR = '#647b89';
const SELECTED_COLOR = '#f5b667';
const EDGE_COLOR = '#263c4b';
const BOUNDARY_FACE_COLOR = new THREE.Color('#42b9b0');
const BOUNDARY_FOCUS_COLOR = new THREE.Color('#58e7d9');
const SECTION_AXES = [0, 1, 2] as const;
const AXIS_NAMES = ['X', 'Y', 'Z'] as const;
const SLIDER_STEPS = 1000;

type Face = THREE.Mesh<THREE.BufferGeometry, THREE.MeshStandardMaterial>;

export default function MeshView({ data, project, mesh, configurationId, focusedGrain, onFocusGrain, boundaries, focusedBoundaries, showBoundary, highlightedGroups, onSelect, onGroupMenu }: {
  data: Preview | null; project: string; mesh: string | null; configurationId?: string; highlightedGroups: readonly string[];
  focusedGrain: string | null; onFocusGrain: (group: string | null) => void;
  onSelect: (name: string, hitGroups: string[]) => void;
  boundaries: Boundary[]; focusedBoundaries: Boundary[]; showBoundary: boolean;
  onGroupMenu: (names: string[], x: number, y: number) => void;
}) {
  const { t, number, dateLocale } = useLanguage();
  const lengthFormat = useMemo(() => new Intl.NumberFormat(dateLocale, { maximumSignificantDigits: 9 }), [dateLocale]);
  const meshLabel = t('meshAccessibility');
  const host = useRef<HTMLDivElement>(null);
  const grainAxes = useRef<HTMLCanvasElement>(null);
  const labAxes = useRef<HTMLCanvasElement>(null);
  const rulerOverlay = useRef<HTMLCanvasElement>(null);
  const axesVisible = useRef(false);
  const facesRef = useRef<Face[]>([]);
  const action = useRef(onSelect);
  const menuAction = useRef(onGroupMenu);
  const focusAction = useRef(onFocusGrain);
  const grainFocus = useRef(focusedGrain);
  const anchor = useRef<GrainAnchor | null>(null);
  focusAction.current = onFocusGrain;
  grainFocus.current = focusedGrain;
  useEffect(() => { anchor.current = null; }, [mesh]);
  const reset = useRef<() => void>(() => {});
  const draw = useRef<() => void>(() => {});
  const cut = useRef<ReturnType<typeof createSectionScene> | undefined>(undefined);
  const glyphs = useRef<{
    lines: LineSegments2;
    outline: LineSegments2;
    length: number;
    layout?: ReturnType<typeof boundaryGeometry>;
  } | undefined>(undefined);
  const [unavailable, setUnavailable] = useState(false);
  const [showOrientations, setShowOrientations] = useState(!!configurationId);
  useEffect(() => {
    if (configurationId) setShowOrientations(true);
  }, [configurationId]);
  const [showCrystalAxes, setShowCrystalAxes] = useState(true);
  const [boundaryData, setBoundaryData] = useState<{ mesh: string; markers: BoundaryMarkers }>();
  const [boundaryError, setBoundaryError] = useState('');
  const [boundaryLegendOpen, setBoundaryLegendOpen] = useState(true);
  const [sectionOpen, setSectionOpen] = useState(false);
  const [sectionAxis, setSectionAxis] = useState<SectionAxis>(0);
  const [sectionStep, setSectionStep] = useState(SLIDER_STEPS / 2);
  const [sectionData, setSectionData] = useState<{ path: string; volume: SectionMesh }>();
  const [sectionError, setSectionError] = useState('');
  const [measuring, setMeasuring] = useState(false);
  const [rulerPoints, setRulerPoints] = useState<RulerPoints>();
  const [rulerMiss, setRulerMiss] = useState(false);
  const ruler = useRef({ measuring, points: rulerPoints });
  ruler.current = { measuring, points: rulerPoints };
  const [pointA, pointB] = rulerPoints ?? [];
  const delta = pointA && pointB ? SECTION_AXES.map((axis) => pointB[axis] - pointA[axis]) : undefined;
  const rulerUnit = t(data?.length_unit === 'mm' ? 'rulerMillimeters' : 'rulerMeshUnits');
  const volume = sectionData && sectionData.path === mesh ? sectionData.volume : undefined;
  const activeSection = sectionOpen && !!data && !!volume;
  const low = volume?.bounds[sectionAxis] ?? 0;
  const high = volume?.bounds[sectionAxis + 3] ?? 0;
  const sectionPosition = low + (high - low) * sectionStep / SLIDER_STEPS;
  const supportsSection = !!data?.elements && data.dimension === 3 &&
    Object.keys(data.types).every((kind) => kind === 'Tetrahedron 4' || kind === 'Hexahedron 8');
  const { legend, colors, hasUnassigned } = useMemo(() => {
    const orientations = new Map(Object.entries(data?.grain_orientations ?? {}));
    const visible = new Set<string>();
    let hasUnassigned = false;
    for (const surface of data?.surface ?? []) {
      for (const group of surface.volume_groups ?? []) {
        if (group !== null && orientations.has(group)) visible.add(group);
        else hasUnassigned = true;
      }
    }
    const palette = new Map<string, string>();
    const colors = new Map<string, string>();
    const groups = [...[...visible].sort(), ...[...orientations.keys()].filter((group) => !visible.has(group)).sort()];
    const legend = groups.map((group) => {
      const angles = orientations.get(group)!;
      const key = angles.join(',');
      const index = palette.size;
      const color = palette.get(key) ?? GRAIN_PALETTE[index] ?? `hsl(${Math.round(index * 137.508) % 360}, 68%, 58%)`;
      palette.set(key, color);
      colors.set(group, color);
      return { group, angles, color };
    });
    hasUnassigned ||= data?.groups.some((group) => group.dimension === data.dimension && !orientations.has(group.name)) ?? false;
    return { legend, colors, hasUnassigned };
  }, [data]);
  const orientationMode = showOrientations && legend.length > 0;
  const displayAxes = orientationMode && showCrystalAxes;
  const markers = boundaryData?.mesh === mesh ? boundaryData?.markers : undefined;
  const focused = focusedBoundaries.length > 0;
  const visibleBoundaries = focused ? focusedBoundaries : boundaries;
  const boundaryVisible = (showBoundary || focused) && visibleBoundaries.length > 0;
  const showBoundaryFaces = showBoundary && boundaries.some(({ group }) => !!group) && data?.dimension === 3;
  action.current = onSelect;
  menuAction.current = onGroupMenu;

  function clearRuler() {
    setRulerPoints(undefined);
    setRulerMiss(false);
  }

  useEffect(clearRuler, [mesh]);

  useEffect(() => {
    if (!boundaryVisible || !mesh || markers) return;
    let active = true;
    setBoundaryError('');
    void api<BoundaryMarkers>('mesh_boundary_markers', { project, mesh }).then((markers) => {
      if (active) setBoundaryData({ mesh, markers });
    }).catch((failure: unknown) => { if (active) setBoundaryError(String(failure)); });
    return () => { active = false; };
  }, [boundaryVisible, project, mesh, markers]);

  useEffect(() => {
    if (!sectionOpen || !supportsSection || !mesh || volume) return;
    let cancelled = false;
    setSectionError('');
    void api<SectionPayload>('mesh_section', { project, mesh }).then((payload) => {
      if (!cancelled) setSectionData({ path: mesh, volume: decodeSectionMesh(payload) });
    }).catch((error: unknown) => { if (!cancelled) setSectionError(String(error)); });
    return () => { cancelled = true; };
  }, [sectionOpen, supportsSection, project, mesh, volume]);

  useEffect(() => {
    if (!host.current || !data?.surface.length) return;
    const partitions = data.surface_partitions ?? {};
    const parts = new Set(Object.values(partitions).flat());
    const area = host.current;
    let renderer: THREE.WebGLRenderer;
    try {
      renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
      setUnavailable(false);
    } catch {
      setUnavailable(true);
      return;
    }
    renderer.localClippingEnabled = true;
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    const canvas = renderer.domElement;
    canvas.tabIndex = 0;
    area.append(canvas);
    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(33, 1, 0.02, 75);
    const controls = new OrbitControls(camera, canvas);
    controls.minDistance = 1;
    controls.maxDistance = 18;
    const light = new THREE.DirectionalLight('#f0fbff', 2.45);
    light.position.set(6, 8, 6);
    scene.add(light, new THREE.AmbientLight('#a9c1d3', 1.15));
    const model = new THREE.Group();
    const faces: Face[] = [];
    for (const [index, surface] of data.surface.entries()) {
      const vertices: number[] = [];
      const edges: number[] = [];
      const grains: (string | null)[] = [];
      for (const [facetIndex, facet] of surface.facets.entries()) {
        const triangles = facetTriangles(facet);
        for (const [a, b, c] of triangles) {
          vertices.push(...facet[a], ...facet[b], ...facet[c]);
          grains.push(surface.volume_groups?.[facetIndex] ?? null);
        }
        facet.forEach((point, i) => edges.push(...point, ...facet[(i + 1) % facet.length]));

      }
      if (!vertices.length) continue;
      const geometry = new THREE.BufferGeometry();
      geometry.setAttribute('position', new THREE.Float32BufferAttribute(vertices, 3));
      geometry.computeVertexNormals();
      const base = PALETTE[index % PALETTE.length];
      const face = new THREE.Mesh(geometry, new THREE.MeshStandardMaterial({ color: base,
        roughness: 1, side: THREE.DoubleSide, polygonOffset: true, polygonOffsetFactor: 1 }));
      const lines = new THREE.BufferGeometry();
      lines.setAttribute('position', new THREE.Float32BufferAttribute(edges, 3));
      const edgeMaterial = new THREE.LineBasicMaterial({ color: EDGE_COLOR, transparent: true, opacity: 0.76 });
      face.userData = { groups: surface.groups, grains, base, edgeMaterial };
      face.add(new THREE.LineSegments(lines, edgeMaterial));
      model.add(face);
      faces.push(face);
    }
    if (!faces.length) {
      renderer.dispose();
      controls.dispose();
      canvas.remove();
      return;
    }
    facesRef.current = faces;
    const bounds = new THREE.Box3().setFromObject(model);
    const center = bounds.getCenter(new THREE.Vector3());
    const size = bounds.getSize(new THREE.Vector3());
    const scale = 2.2 / Math.max(1e-10, size.x, size.y, size.z);
    model.position.copy(center.multiplyScalar(-scale));
    model.scale.setScalar(scale);
    scene.add(model);
    const boundaryMaterial = new LineMaterial({ vertexColors: true, depthWrite: false, linewidth: 2.7, alphaToCoverage: true });
    const boundaryLines = new LineSegments2(undefined, boundaryMaterial);
    const outlineMaterial = new LineMaterial({ color: '#162b37', depthWrite: false, linewidth: 5, alphaToCoverage: true });
    const boundaryOutline = new LineSegments2(boundaryLines.geometry, outlineMaterial);
    boundaryLines.visible = false;
    boundaryOutline.visible = false;
    boundaryOutline.renderOrder = 1;
    boundaryLines.renderOrder = 2;
    model.add(boundaryOutline, boundaryLines);
    glyphs.current = { lines: boundaryLines, outline: boundaryOutline, length: .20 / scale };
    const section = createSectionScene(model, [boundaryMaterial, outlineMaterial, ...faces.flatMap((face) => [face.material, face.userData.edgeMaterial])],
      colors, UNASSIGNED_COLOR);
    const rulerScene = rulerOverlay.current ? createMeshRuler(rulerOverlay.current, model, data.surface) : undefined;
    cut.current = section;
    const grid = new THREE.GridHelper(12, 42, '#3c5665', '#263943');
    grid.position.y = -scale * size.y / 2 - 0.12;
    scene.add(grid);
    const axes = grainAxes.current && labAxes.current
      ? createAxesOverlay(data, model, faces, grainAxes.current, labAxes.current)
      : undefined;

    function render() {
      if (boundaryLines.visible) glyphs.current?.layout?.updateView(camera, model, section.plane, area.clientWidth, area.clientHeight);
      renderer.render(scene, camera);
      axes?.draw(camera, axesVisible.current, grainFocus.current, anchor.current, section.plane, section.cap, section.samples);
      rulerScene?.draw(camera, ruler.current.measuring ? ruler.current.points : undefined);
    }
    function fit() {
      const tall = area.clientHeight / Math.max(area.clientWidth, 1);
      camera.position.set(4.5, 3.2, 4.8).multiplyScalar(Math.max(1, tall * 0.83));
      controls.target.set(0, 0, 0);
      controls.update();
      render();
    }
    function resize() {
      camera.aspect = Math.max(1, area.clientWidth) / Math.max(1, area.clientHeight);
      camera.updateProjectionMatrix();
      renderer.setSize(area.clientWidth, area.clientHeight);
      axes?.resize(area.clientWidth, area.clientHeight, renderer.getPixelRatio());
      rulerScene?.resize(area.clientWidth, area.clientHeight, renderer.getPixelRatio());
      render();
    }
    const sizeObserver = new ResizeObserver(resize);
    sizeObserver.observe(area);
    controls.addEventListener('change', render);
    reset.current = fit;
    draw.current = render;
    resize();
    fit();

    const picker = new THREE.Raycaster();
    function closestHit(cursor: THREE.Vector2) {
      picker.setFromCamera(cursor, camera);
      const plane = section.plane;
      const surfaceHit = picker.intersectObjects(faces, false).find((hit) => !plane || plane.distanceToPoint(hit.point) >= -1e-6);
      const sliceHit = section.cap.visible ? picker.intersectObject(section.cap, false)[0] : undefined;
      return sliceHit && (!surfaceHit || sliceHit.distance < surfaceHit.distance) ? sliceHit : surfaceHit;
    }

    let origin: { x: number; y: number; button: number; pointer: number } | null = null;
    const begin = (event: PointerEvent) => {
      origin = event.isPrimary && (event.button >= 0 && event.button <= 2)
        ? { x: event.clientX, y: event.clientY, button: event.button, pointer: event.pointerId } : null;
    };
    const move = (event: PointerEvent) => {
      if (origin && Math.hypot(event.clientX - origin.x, event.clientY - origin.y) > 4) origin = null;
    };
    const pick = (event: PointerEvent) => {
      const start = origin;
      origin = null;
      if (!start || event.pointerId !== start.pointer || event.button !== start.button
        || Math.hypot(event.clientX - start.x, event.clientY - start.y) > 4) return;
      const box = canvas.getBoundingClientRect();
      const x = event.clientX - box.left;
      const y = event.clientY - box.top;
      if (event.button === 1) {
        const hit = closestHit(new THREE.Vector2(2 * x / box.width - 1, 1 - 2 * y / box.height));
        const group: string | null = hit?.faceIndex != null ? hit.object.userData.grains?.[hit.faceIndex] ?? null : null;
        anchor.current = group && hit ? { group, point: model.worldToLocal(hit.point.clone()), cut: hit.object === section.cap } : null;
        focusAction.current(group);
        draw.current();
        return;
      }
      if (ruler.current.measuring) {
        if (event.button !== 0) return;
        const point = rulerScene?.pick(x, y, camera, section.plane, section.currentCut, (position, cursor) => {
          const hit = closestHit(cursor);
          return !hit || hit.distance + 1e-5 >= picker.ray.origin.distanceTo(position);
        });
        setRulerMiss(!point);
        if (point) setRulerPoints((current) => current?.length === 1 ? [current[0], point] : [point]);
        return;
      }
      const hit = closestHit(new THREE.Vector2(2 * x / box.width - 1, 1 - 2 * y / box.height));
      const hitGroups: string[] = hit?.object.userData.groups ?? [];
      const groups = hitGroups.filter((group) =>
        !Object.hasOwn(partitions, group));
      const primary = groups.find((group) => parts.has(group)) ?? groups[0];
      if (event.button === 0) action.current(primary ?? '', hitGroups);
      if (event.button === 2 && groups.length) menuAction.current(groups, event.clientX, event.clientY);
    };
    const cancel = () => { origin = null; };
    const auxiliary = (e: MouseEvent) => { if (e.button === 1) e.preventDefault(); };
    canvas.addEventListener('auxclick', auxiliary);
    canvas.addEventListener('pointerdown', begin);
    canvas.addEventListener('pointermove', move);
    canvas.addEventListener('pointerup', pick);
    canvas.addEventListener('pointercancel', cancel);
    return () => {
      sizeObserver.disconnect();
      canvas.removeEventListener('auxclick', auxiliary);
      canvas.removeEventListener('pointerdown', begin);
      canvas.removeEventListener('pointermove', move);
      canvas.removeEventListener('pointerup', pick);
      canvas.removeEventListener('pointercancel', cancel);
      controls.dispose();
      scene.traverse((object) => {
        if (object instanceof THREE.Mesh || object instanceof THREE.LineSegments) {
          // The colored strokes and their outline share one geometry.
          if (object !== boundaryOutline) object.geometry.dispose();
          object.material.dispose();
        }
      });
      renderer.dispose();
      canvas.remove();
      facesRef.current = [];
      glyphs.current = undefined;
      cut.current = undefined;
      draw.current = () => {};
      reset.current = () => {};
    };
  }, [data, colors]);

  useEffect(() => draw.current(), [measuring, rulerPoints]);

  useEffect(() => {
    if (!glyphs.current) return;
    const { lines, outline, length } = glyphs.current;
    lines.visible = outline.visible = boundaryVisible && !!markers;
    if (lines.visible && markers) {
      lines.material.linewidth = focused ? 4 : 2.7;
      outline.material.linewidth = focused ? 7 : 5;
      lines.geometry.dispose();
      glyphs.current.layout = boundaryGeometry(visibleBoundaries, markers, length, data?.dimension ?? 3, data?.bounds);
      lines.geometry = outline.geometry = glyphs.current.layout.geometry;
    }
    draw.current();
  }, [data, visibleBoundaries, markers, boundaryVisible, focused]);

  useEffect(() => {
    const frame = requestAnimationFrame(() => {
      const settings: SectionCut | null = activeSection && sectionStep < SLIDER_STEPS
        ? { mesh: volume, axis: sectionAxis, position: sectionPosition } : null;
      cut.current?.update(settings);
      draw.current();
    });
    return () => cancelAnimationFrame(frame);
  }, [data, activeSection, volume, sectionAxis, sectionPosition, sectionStep]);

  useEffect(() => {
    axesVisible.current = displayAxes;
    const selected = new Set(highlightedGroups);
    const focusGroups = new Set(focusedBoundaries.map(({ group }) => group));
    const boundaryGroups = new Set(showBoundaryFaces ? boundaries.map(({ group }) => group) : []);
    facesRef.current.forEach((face) => {
      const groups: string[] = face.userData.groups;
      const highlighted = groups.some((group) => selected.has(group));
      const hasBoundary = groups.some((group) => boundaryGroups.has(group));
      const hasFocus = groups.some((group) => focusGroups.has(group));
      const useColors = orientationMode || !!focusedGrain;
      const base = hasFocus ? BOUNDARY_FOCUS_COLOR.getStyle() : highlighted ? SELECTED_COLOR : face.userData.base;
      colorGrains(face.geometry, face.userData.grains, colors, orientationMode, focusedGrain, base, UNASSIGNED_COLOR);
      if (face.material.vertexColors !== useColors) {
        face.material.vertexColors = useColors;
        face.material.needsUpdate = true;
      }
      face.material.color.set(useColors ? '#ffffff' : base);
      if (hasBoundary && !highlighted && !orientationMode) {
        face.material.color.lerp(BOUNDARY_FACE_COLOR, 0.55);
      }
      face.material.emissive.copy(hasFocus ? BOUNDARY_FOCUS_COLOR : BOUNDARY_FACE_COLOR);
      face.material.emissiveIntensity = hasFocus ? 0.32 : orientationMode && hasBoundary ? 0.30 : 0;
      face.userData.edgeMaterial.color.set(orientationMode && highlighted && !hasFocus ? SELECTED_COLOR : EDGE_COLOR);
    });
    cut.current?.highlight(orientationMode, focusedGrain);
    draw.current();
  }, [highlightedGroups, data, colors, focusedGrain, orientationMode, displayAxes, boundaries, focusedBoundaries, showBoundaryFaces]);

  const selectionLabel = highlightedGroups.join(', ');
  const canvasLabel = measuring ? t(pointA && !pointB ? 'rulerPickB' : 'rulerPickA') : meshLabel;
  useEffect(() => {
    host.current?.querySelector('canvas')?.setAttribute('aria-label', canvasLabel);
  }, [data, canvasLabel]);

  return <section className="viewport" aria-label={t('meshView')} onKeyDown={(event) => {
    if (event.key !== 'Escape' || event.defaultPrevented) return;
    if (measuring) { setMeasuring(false); clearRuler(); }
    else if (focusedGrain) onFocusGrain(null);
  }}>
    <div className="viewport-toolbar">
      <div className="viewport-label"><Box size={16}/> <span>{t('mesh')}</span>{selectionLabel && <span className="selected-tag" title={selectionLabel}>{selectionLabel}</span>}</div>
      {focusedGrain && <button className="grain-focus-tag" type="button" onClick={() => onFocusGrain(null)}
        aria-label={t('clearGrainFocus') + ' ' + focusedGrain} title={t('clearGrainFocus')}>
        {focusedGrain}<X size={13}/></button>}
      {data && !unavailable && <div className="viewport-tools">
        <div className="orientation-controls">
          <label className="orientation-toggle" title={legend.length ? undefined : t('noGrainOrientations')}>
            <input type="checkbox" checked={orientationMode} disabled={!legend.length} onChange={(event) => setShowOrientations(event.currentTarget.checked)}/>
            {t('grainOrientations')}
          </label>
          {orientationMode && <label className="orientation-toggle">
            <input type="checkbox" checked={showCrystalAxes} onChange={(event) => setShowCrystalAxes(event.currentTarget.checked)}/>
            {t('crystalAxes')}
          </label>}
        </div>
        <button className="icon-btn view-reset" title={t('fitMesh')} aria-label={t('fitMesh')} onClick={() => reset.current()}><Maximize size={17}/></button>
      </div>}
    </div>
    <div className={measuring ? 'canvas-host measuring' : 'canvas-host'} ref={host}/>
    <canvas className="crystal-axes" ref={grainAxes} hidden={(!displayAxes && !focusedGrain) || unavailable} aria-hidden="true"/>
    <canvas className="ruler-overlay" ref={rulerOverlay} hidden={!measuring || unavailable} aria-hidden="true"/>
    <LaboratoryAxes canvas={labAxes} hidden={!data?.surface.length || unavailable}/>
    {!data && <div className="empty-view"><Box size={56} strokeWidth={0.85}/><p>{t('emptyMesh')}</p></div>}
    {unavailable && <div className="empty-view"><MousePointer2 size={32}/><p>{t('unavailableMesh')}</p></div>}
    {data && !unavailable && <div className="section-tools">
      <div className="mesh-tools">
        <button type="button" className="button compact section-toggle" disabled={!supportsSection}
          aria-pressed={sectionOpen} title={supportsSection ? undefined : t('sectionRequiresVolume')}
          onClick={() => setSectionOpen(!sectionOpen)}><ScanLine size={15}/>{t('meshSection')}</button>
        <button type="button" className="button compact section-toggle ruler-toggle" disabled={!data.surface.length}
          aria-pressed={measuring} onClick={() => {
            setMeasuring(!measuring);
            clearRuler();
          }}><Ruler size={15}/>{t('meshRuler')}</button>
      </div>
      {sectionOpen && supportsSection && <div className="section-panel">
        <div className="segmented" role="group" aria-label={t('sectionAxis')}>
          {SECTION_AXES.map((axis) => <button key={axis} type="button" aria-pressed={axis === sectionAxis}
            onClick={() => setSectionAxis(axis)}>{AXIS_NAMES[axis]}</button>)}
        </div>
        {volume ? <label className="section-position">
          <span>{t('sectionPosition')}</span>
          <span className="section-value">{AXIS_NAMES[sectionAxis]} = {number.format(sectionPosition)}</span>
          <input type="range" min={0} max={SLIDER_STEPS} value={sectionStep}
            aria-label={t('sectionPosition')} aria-valuetext={`${AXIS_NAMES[sectionAxis]} = ${number.format(sectionPosition)}`}
            onChange={(event) => setSectionStep(event.currentTarget.valueAsNumber)}/>
        </label> : <p className={sectionError ? 'section-error' : 'muted'} role={sectionError ? 'alert' : 'status'}>
          {sectionError || t('sectionLoading')}
        </p>}
      </div>}
      {boundaryVisible && <details className="section-panel boundary-legend" open={boundaryLegendOpen}
        onToggle={(event) => setBoundaryLegendOpen(event.currentTarget.open)}>
        <summary>
          <ChevronRight size={13} aria-hidden="true"/>
          {t('boundaryLegend')}
        </summary>
        <div className="boundary-legend-body">
          {boundaryError || !markers ? <p role={boundaryError ? 'alert' : 'status'}>{boundaryError || t('boundaryMarkersLoading')}</p>
            : visibleBoundaries.some(({ group, kind }) => kind === 'periodic' || group && markers[group]?.length) ? <>
              <ul>{showBoundaryFaces && <li><span style={{ backgroundColor: BOUNDARY_FACE_COLOR.getStyle() }} aria-hidden="true"/>{t('boundaryFaces')}</li>}
                {visibleBoundaries.some(({ kind }) => kind === 'periodic') && <li><span style={{ backgroundColor: BOUNDARY_COLORS.periodic }} aria-hidden="true"/>{t('periodicCell')}</li>}
                {visibleBoundaries.some(({ group }) => group) && ([['fixed', 'fixedAxes'], ['displacement', 'displacement'], ['pressure', 'pressure']] as const).map(([key, label]) =>
                <li key={key}><span style={{ backgroundColor: BOUNDARY_COLORS[key] }} aria-hidden="true"/>{t(label)}</li>)}</ul>
              <p>{t('boundaryMarkerValues')}</p>
            </> : <p role="status">{t('noBoundaryMarkerGeometry')}</p>}
        </div>
      </details>}
    </div>}
    {orientationMode && !unavailable && <div className="orientation-legend" role="region" aria-label={t('bungeAngles')} tabIndex={0}>
      <p>{t('bungeAngles')}</p>
      <ul aria-label={t('grainOrientations')}>
        {legend.map(({ group, angles, color }) => <li key={group}>
          <button type="button" className="grain-legend-button" aria-pressed={focusedGrain === group} aria-label={group}
            onClick={() => { anchor.current = null; onFocusGrain(focusedGrain === group ? null : group); }}>
          <span className="orientation-swatch" style={{ backgroundColor: color }} aria-hidden="true"/>
          <span className="orientation-group" title={group}>{group}</span>
          <span className="orientation-angles">{angles.map((angle) => `${number.format(angle * 180 / Math.PI)}°`).join(' · ')}</span></button>
        </li>)}
        {hasUnassigned && <li><span className="orientation-swatch" style={{ backgroundColor: UNASSIGNED_COLOR }} aria-hidden="true"/>
          <span>{t('noFacetOrientation')}</span></li>}
      </ul>
    </div>}
    {measuring && data && !unavailable && <aside className="ruler-panel" aria-label={t('meshRuler')}>
      <div className="ruler-reading" role="status">
        {delta ? <>
          <div className="ruler-distance">{t('rulerDistance')} <strong>{lengthFormat.format(Math.hypot(...delta))}</strong> {rulerUnit}</div>
          <div className="ruler-deltas">{delta.map((value, axis) => <span key={axis}>Δ{AXIS_NAMES[axis]} {lengthFormat.format(value)}</span>)}</div>
        </> : <p>{t(pointA ? 'rulerPickB' : 'rulerPickA')}</p>}
        {rulerMiss && <p className="ruler-miss">{t('rulerNoNode')}</p>}
      </div>
      {(rulerPoints || rulerMiss) && <button className="icon-btn subtle" type="button" onClick={clearRuler}
        title={t('rulerReset')} aria-label={t('rulerReset')}><X size={15}/></button>}
    </aside>}
    {data && <div className="viewport-footer"><span>{number.format(data.nodes)} {t('nodeCount')}</span><span>{number.format(data.elements)} {t('elementCount')}</span>{!measuring && <span title={t('selectOrRotate')}><MousePointer2 size={12}/></span>}</div>}
  </section>;
}
