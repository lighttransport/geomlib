// Tangent-space comparison: run up to four tangent algorithms on one mesh,
// diff them per face corner, and shade with tangent-sensitive materials.

import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { RoomEnvironment } from 'three/examples/jsm/environments/RoomEnvironment.js';
import { computeMikkTSpaceTangents, mergeVertices } from 'three/examples/jsm/utils/BufferGeometryUtils.js';
import { loadMeshFromFile, SUPPORTED_EXTENSIONS } from './meshLoaders.js';

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------

const LAYER_A = 1;
const LAYER_B = 2;
const MAX_TRIANGLES = 2_000_000;
const DEFAULT_BOUNDARY = 0; // circle

const ALGORITHM_LABELS = {
  swta: 'geomlib SWTA',
  mikk: 'geomlib MikkTSpace',
  three: 'three.js computeTangents()',
  mikktspace: 'Reference MikkTSpace',
};

const TANGENT_FLAG_DEGENERATE = 0x1;
const TANGENT_FLAG_SEAM = 0x2;
const TANGENT_FLAG_ZERO_UV = 0x4;

// ---------------------------------------------------------------------------
// State
// ---------------------------------------------------------------------------

const state = {
  geomlib: null,
  mikkTSpace: null,

  source: null, // { baseGeometry } — authored, recentered, indexed
  active: null, // baseGeometry or a V-flipped clone
  activeOwned: null, // the flipped clone when active !== baseGeometry
  flipV: false,
  uvSynthesized: false,

  view: 'diff',
  layout: 'overlay',
  showGlyphs: false,
  showSeams: false,
  heatmapRange: 30,
  materialMode: 'normal',
  normalScale: 1.0,
  rotateB: 0,

  algorithmA: 'swta',
  algorithmB: 'mikk',

  results: {},
  diff: null,

  meshA: null,
  meshB: null,
  glyphs: null,
  seamOverlay: null,

  cornerGeometry: null,
  cornerIndex: null,
};

let scene, camera, renderer, controls;
let normalTexture, checkerTexture, matcapTexture;
// uiBusy drives the cursor/status only; recomputing guards against overlapping
// tangent runs. They are separate because loading a file must wait on the load
// but still allow the follow-up recompute() to run.
let uiBusy = false;
let recomputing = false;
let pendingRecompute = false;

// ---------------------------------------------------------------------------
// DOM helpers
// ---------------------------------------------------------------------------

const $ = (id) => document.getElementById(id);

function setStatus(message, isError = false) {
  const el = $('alg-status');
  el.textContent = message || '';
  el.style.color = isError ? 'var(--danger)' : '';
}

function setBanner(message, isError = false) {
  const el = $('uv-banner');
  el.hidden = !message;
  el.textContent = message || '';
  el.classList.toggle('error', isError);
}

function showLoading(show) {
  $('loading').classList.toggle('hidden', !show);
}

function formatMs(ms) {
  if (!Number.isFinite(ms)) return '—';
  if (ms < 1) return `${(ms * 1000).toFixed(0)} µs`;
  if (ms < 1000) return `${ms.toFixed(1)} ms`;
  return `${(ms / 1000).toFixed(2)} s`;
}

function setBusy(value, label) {
  uiBusy = value;
  document.body.style.cursor = value ? 'progress' : '';
  if (value && label) setStatus(label);
}

// ---------------------------------------------------------------------------
// Three.js bootstrap
// ---------------------------------------------------------------------------

function initThree() {
  scene = new THREE.Scene();
  scene.background = new THREE.Color(0x14161a);

  camera = new THREE.PerspectiveCamera(50, 1, 0.01, 2000);
  camera.position.set(2.2, 1.8, 2.8);
  camera.layers.enableAll();

  renderer = new THREE.WebGLRenderer({ antialias: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  renderer.toneMapping = THREE.ACESFilmicToneMapping;

  $('canvas-wrap').appendChild(renderer.domElement);

  controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.08;
  controls.minDistance = 0.2;
  controls.maxDistance = 50;

  const pmrem = new THREE.PMREMGenerator(renderer);
  scene.environment = pmrem.fromScene(new RoomEnvironment(), 0.04).texture;
  pmrem.dispose();

  const addLight = (light) => {
    light.layers.enableAll(); // visible in every render layer
    scene.add(light);
  };
  addLight(new THREE.HemisphereLight(0xffffff, 0x334455, 0.5));

  const key = new THREE.DirectionalLight(0xffffff, 1.6);
  key.position.set(3, 5, 4);
  addLight(key);

  const rim = new THREE.DirectionalLight(0x88bbff, 0.7);
  rim.position.set(-4, 1, -3);
  addLight(rim);

  normalTexture = makeNormalTexture();
  checkerTexture = makeCheckerTexture();
  matcapTexture = makeMatcapTexture();

  window.addEventListener('resize', onResize);
  onResize();
  renderer.setAnimationLoop(render);
}

function onResize() {
  const wrap = $('canvas-wrap');
  const w = Math.max(1, wrap.clientWidth);
  const h = Math.max(1, wrap.clientHeight);
  renderer.setSize(w, h, false);
  renderer.domElement.style.width = '100%';
  renderer.domElement.style.height = '100%';
  updateCameraAspect();
}

// In split layout each pane is w/2 by h, so the camera must match that aspect
// or the halves are squeezed horizontally.
function updateCameraAspect() {
  const wrap = $('canvas-wrap');
  const w = Math.max(1, wrap.clientWidth);
  const h = Math.max(1, wrap.clientHeight);
  camera.aspect = (state.layout === 'split' ? w / 2 : w) / h;
  camera.updateProjectionMatrix();
}

function render() {
  controls.update();

  const w = $('canvas-wrap').clientWidth;
  const h = $('canvas-wrap').clientHeight;

  if (state.layout === 'split') {
    renderer.setScissorTest(true);

    renderer.setViewport(0, 0, w / 2, h);
    renderer.setScissor(0, 0, w / 2, h);
    camera.layers.set(LAYER_A);
    renderer.render(scene, camera);

    renderer.setViewport(w / 2, 0, w / 2, h);
    renderer.setScissor(w / 2, 0, w / 2, h);
    camera.layers.set(LAYER_B);
    renderer.render(scene, camera);

    renderer.setScissorTest(false);
    renderer.setViewport(0, 0, w, h);
  } else {
    camera.layers.enableAll();
    renderer.setScissorTest(false);
    renderer.setViewport(0, 0, w, h);
    renderer.render(scene, camera);
  }
}

// ---------------------------------------------------------------------------
// Procedural textures
// ---------------------------------------------------------------------------

function makeNormalTexture(size = 256) {
  const canvas = document.createElement('canvas');
  canvas.width = canvas.height = size;
  const ctx = canvas.getContext('2d');
  const img = ctx.createImageData(size, size);

  const height = (u, v) =>
    Math.sin(u * Math.PI * 8) * 0.5 +
    Math.sin(v * Math.PI * 6 + 1.3) * 0.35 +
    Math.sin((u + v) * Math.PI * 5) * 0.25;

  const e = 1 / size;
  for (let y = 0; y < size; y++) {
    for (let x = 0; x < size; x++) {
      const u = x / size, v = y / size;
      // A strong bump slope keeps tangent error clearly visible in shading.
      const dx = -(height(u + e, v) - height(u - e, v)) * size * 0.06;
      const dy = -(height(u, v + e) - height(u, v - e)) * size * 0.06;
      const len = Math.hypot(dx, dy, 1);
      const i = (y * size + x) * 4;
      img.data[i + 0] = Math.round(((dx / len) * 0.5 + 0.5) * 255);
      img.data[i + 1] = Math.round(((dy / len) * 0.5 + 0.5) * 255);
      img.data[i + 2] = Math.round(((1 / len) * 0.5 + 0.5) * 255);
      img.data[i + 3] = 255;
    }
  }
  ctx.putImageData(img, 0, 0);

  const tex = new THREE.CanvasTexture(canvas);
  tex.wrapS = tex.wrapT = THREE.RepeatWrapping;
  tex.anisotropy = 4;
  return tex;
}

function makeCheckerTexture(size = 512) {
  const canvas = document.createElement('canvas');
  canvas.width = canvas.height = size;
  const ctx = canvas.getContext('2d');
  const cells = 16;
  const step = size / cells;
  for (let y = 0; y < cells; y++) {
    for (let x = 0; x < cells; x++) {
      ctx.fillStyle = (x + y) % 2 === 0 ? '#cfd6e0' : '#46505f';
      ctx.fillRect(x * step, y * step, step, step);
    }
  }
  ctx.strokeStyle = 'rgba(255,120,60,0.9)';
  ctx.lineWidth = 2;
  for (let y = 0; y < cells; y++) {
    for (let x = 0; x < cells; x++) {
      const cx = x * step + step / 2;
      const cy = y * step + step / 2;
      ctx.beginPath();
      ctx.moveTo(cx - step * 0.25, cy);
      ctx.lineTo(cx + step * 0.25, cy);
      ctx.stroke();
    }
  }
  const tex = new THREE.CanvasTexture(canvas);
  tex.wrapS = tex.wrapT = THREE.RepeatWrapping;
  tex.anisotropy = 4;
  return tex;
}

function makeMatcapTexture(size = 256) {
  const canvas = document.createElement('canvas');
  canvas.width = canvas.height = size;
  const ctx = canvas.getContext('2d');
  const g = ctx.createRadialGradient(size * 0.35, size * 0.3, size * 0.05,
                                     size * 0.5, size * 0.5, size * 0.6);
  g.addColorStop(0, '#ffffff');
  g.addColorStop(0.35, '#9fb6d6');
  g.addColorStop(0.75, '#4a5872');
  g.addColorStop(1, '#1b1f27');
  ctx.fillStyle = g;
  ctx.fillRect(0, 0, size, size);
  return new THREE.CanvasTexture(canvas);
}

// ---------------------------------------------------------------------------
// Geomlib module + reference MikkTSpace
// ---------------------------------------------------------------------------

async function loadGeomlib() {
  const url = new URL(`${import.meta.env.BASE_URL}geomlib.js`, window.location.href);
  const { default: createGeomlibModule } = await import(/* @vite-ignore */ url.href);
  return createGeomlibModule();
}

async function ensureMikkTSpace() {
  if (state.mikkTSpace) return state.mikkTSpace;
  const mod = await import('three/examples/jsm/libs/mikktspace.module.js');
  await mod.ready;
  state.mikkTSpace = mod;
  return mod;
}

// ---------------------------------------------------------------------------
// Geometry pipeline
// ---------------------------------------------------------------------------

function applyFlipV(geometry) {
  const g = geometry.clone();
  const uv = g.getAttribute('uv');
  if (!uv) return g;
  const arr = uv.array;
  for (let i = 1; i < arr.length; i += 2) arr[i] = 1 - arr[i];
  uv.needsUpdate = true;
  return g;
}

// The flipped geometry is a disposable clone of the base; free the previous one
// so toggling the V axis repeatedly does not leak GPU buffers.
function refreshActive() {
  const owned = state.activeOwned;
  if (owned && owned !== state.source?.baseGeometry) owned.dispose();

  if (!state.source) {
    state.active = null;
    state.activeOwned = null;
    return;
  }
  if (state.flipV) {
    state.active = applyFlipV(state.source.baseGeometry);
    state.activeOwned = state.active;
  } else {
    state.active = state.source.baseGeometry;
    state.activeOwned = null;
  }
}

function activeGeometry() {
  return state.active;
}

function hasUvs(geometry) {
  return !!geometry?.getAttribute('uv');
}

// Recenter in place so orbit controls pivot on the mesh, then frame the camera.
function recenterAndFrame(geometry) {
  geometry.computeBoundingBox();
  const center = geometry.boundingBox.getCenter(new THREE.Vector3());
  const size = geometry.boundingBox.getSize(new THREE.Vector3());
  const radius = Math.max(size.x, size.y, size.z) * 0.5 || 1;

  const p = geometry.getAttribute('position').array;
  for (let i = 0; i < p.length; i += 3) {
    p[i] -= center.x;
    p[i + 1] -= center.y;
    p[i + 2] -= center.z;
  }
  geometry.getAttribute('position').needsUpdate = true;
  geometry.computeBoundingBox();
  geometry.computeBoundingSphere();

  controls.target.set(0, 0, 0);
  camera.position.set(radius * 1.6, radius * 1.2, radius * 2.0);
  camera.near = radius * 0.01;
  camera.far = radius * 100;
  camera.updateProjectionMatrix();
  controls.minDistance = radius * 0.3;
  controls.maxDistance = radius * 20;
  controls.update();
}

// Build the per-corner (non-indexed) geometry and verify corner order matches
// the index buffer — every diff below depends on that invariant.
function buildCornerIndex() {
  const geom = activeGeometry();
  if (!geom) return;

  const index = geom.getIndex().array;
  const corner = geom.toNonIndexed();

  const cp = corner.getAttribute('position').array;
  const sp = geom.getAttribute('position').array;
  const probes = [0, 1, 2, Math.floor(index.length / 2), index.length - 1];
  for (const c of probes) {
    const v = index[c];
    for (let k = 0; k < 3; k++) {
      if (Math.abs(cp[c * 3 + k] - sp[v * 3 + k]) > 1e-6) {
        throw new Error('Internal: corner order does not match the index buffer');
      }
    }
  }

  state.cornerGeometry?.dispose();
  state.cornerGeometry = corner;
  state.cornerIndex = new Uint32Array(index);
}

// Every downstream step assumes an indexed geometry. three's polyhedra (and
// some loaders) produce non-indexed geometries, so synthesize the identity
// index up front rather than special-casing each sample.
function ensureIndexed(geometry) {
  if (geometry.getIndex()) return geometry;
  const count = geometry.getAttribute('position').count;
  const idx = new Uint32Array(count);
  for (let i = 0; i < count; i++) idx[i] = i;
  geometry.setIndex(new THREE.BufferAttribute(idx, 1));
  return geometry;
}

function setSource(inputGeometry, { flipV = false } = {}) {
  const geometry = ensureIndexed(inputGeometry);
  const index = geometry.getIndex();
  const triangleCount = index.count / 3;
  if (triangleCount > MAX_TRIANGLES) {
    throw new Error(`Mesh has ${Math.round(triangleCount).toLocaleString()} triangles, ` +
                    `above the ${MAX_TRIANGLES.toLocaleString()} limit`);
  }

  state.cornerGeometry?.dispose();
  state.cornerGeometry = null;
  state.results = {};
  state.diff = null;
  state.flipV = flipV;
  state.uvSynthesized = false;

  // Replace the source entirely: free the previous active clone and the old
  // base geometry (the caller may reuse it, e.g. when re-parameterizing).
  if (state.activeOwned) state.activeOwned.dispose();
  if (state.source?.baseGeometry && state.source.baseGeometry !== geometry) {
    state.source.baseGeometry.dispose();
  }
  state.activeOwned = null;

  state.source = { baseGeometry: geometry };
  recenterAndFrame(geometry); // mutate positions first...
  refreshActive(); // ...then derive the active (possibly flipped) geometry
  buildCornerIndex();

  $('chk-flip-v').checked = flipV;
  $('seam-info').textContent = '';
  updateMeshInfo();
  updateUvBanner();
}

function updateMeshInfo() {
  const geom = activeGeometry();
  if (!geom) {
    $('mesh-info').textContent = '';
    return;
  }
  const tris = geom.getIndex().count / 3;
  const verts = geom.getAttribute('position').count;
  $('mesh-info').innerHTML =
    `Triangles: ${tris.toLocaleString()} · Vertices: ${verts.toLocaleString()}` +
    (hasUvs(geom) ? '' : ' · <span class="warn">no UVs</span>');
}

function updateUvBanner() {
  const geom = activeGeometry();
  const paramButton = $('btn-param');
  const splitButton = $('btn-split-seams');
  if (!geom) {
    setBanner('');
    paramButton.disabled = true;
    splitButton.disabled = true;
    return;
  }
  paramButton.disabled = false;
  // Splitting only makes sense once the mesh has UVs to disagree about.
  splitButton.disabled = !hasUvs(geom);
  if (hasUvs(geom)) {
    setBanner(state.uvSynthesized
      ? 'UVs were synthesized by geomlib parameterization. Tangent quality here ' +
        'reflects the parameterization as well as the tangent algorithm; the seams it ' +
        'introduces are exactly where algorithms tend to differ.'
      : '');
  } else {
    setBanner('This mesh has no UVs, and every tangent algorithm needs them. ' +
              'Use “Re-parameterize now” to synthesize a UV layout.');
  }
}

// Duplicate seam vertices in the active geometry so SWTA has an unambiguous
// frame at every vertex. The result replaces the source geometry in place.
function splitSeamsNow() {
  if (!state.source || recomputing) return;
  const geom = activeGeometry();
  if (!hasUvs(geom)) return;

  try {
    const pos = geom.getAttribute('position').array;
    const normals = geom.getAttribute('normal');
    const uv = geom.getAttribute('uv').array;
    const idx = geom.getIndex().array;

    const mesh = state.geomlib.createMeshFromArrays(
      pos, normals ? normals.array : [], uv, idx);
    if (!mesh) throw new Error('geomlib could not build the mesh');

    let splits;
    let newPos, newNrm, newUv, newIdx, newUvs;
    try {
      splits = state.geomlib.splitSeams(mesh);
      if (splits < 0) throw new Error(`seam split failed (${splits})`);
      newPos = mesh.getVertices();
      newNrm = mesh.getNormals();
      newIdx = mesh.getIndices();
      newUvs = mesh.getUVs();
    } finally {
      mesh.delete();
    }

    // Rebuild the base geometry from the split arrays. The active geometry is
    // the one that was split, so adopt it with its UV convention: when flipping
    // V, unflip first so the base stays in the original convention.
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.Float32BufferAttribute(new Float32Array(newPos), 3));
    g.setAttribute('normal', new THREE.Float32BufferAttribute(new Float32Array(newNrm), 3));
    const uvArr = new Float32Array(newUvs);
    if (state.flipV) {
      for (let i = 1; i < uvArr.length; i += 2) uvArr[i] = 1 - uvArr[i];
    }
    g.setAttribute('uv', new THREE.Float32BufferAttribute(uvArr, 2));
    g.setIndex(new THREE.BufferAttribute(new Uint32Array(newIdx), 1));

    setSource(g, { flipV: state.flipV });
    $('seam-info').textContent = splits > 0
      ? `Split ${splits} seam vertex${splits === 1 ? '' : 'es'}.`
      : 'No UV seams found — nothing to split.';
    recompute();
  } catch (error) {
    console.error(error);
    setBanner(error.message, true);
    setStatus(error.message, true);
  }
}

// ---------------------------------------------------------------------------
// Tangent algorithms — all output per-corner Float32Array(4*3*T)
// ---------------------------------------------------------------------------

function runGeomlibAlgorithm(algorithm) {
  const geom = activeGeometry();
  const pos = geom.getAttribute('position').array;
  const nrm = geom.getAttribute('normal')?.array ?? [];
  const uv = geom.getAttribute('uv').array;
  const idx = geom.getIndex().array;

  const mesh = state.geomlib.createMeshFromArrays(pos, nrm, uv, idx);
  if (!mesh) throw new Error('geomlib could not build the mesh');

  try {
    const native = algorithm === 'mikk' ? 1 : 0;
    const t0 = performance.now();
    const out = state.geomlib.computeTangentFrames(mesh, native);
    const ms = performance.now() - t0;

    if (!out.success) throw new Error(out.error || 'tangent computation failed');
    return {
      tangents: new Float32Array(out.tangents),
      flags: out.flags ? new Uint8Array(out.flags) : null,
      stats: out.stats,
      ms,
    };
  } finally {
    mesh.delete();
  }
}

function expandPerVertex(tangents, flags) {
  const n = state.cornerIndex.length;
  const out = new Float32Array(n * 4);
  const outFlags = flags ? new Uint8Array(n) : null;
  for (let c = 0; c < n; c++) {
    const v = state.cornerIndex[c];
    out[c * 4 + 0] = tangents[v * 4 + 0];
    out[c * 4 + 1] = tangents[v * 4 + 1];
    out[c * 4 + 2] = tangents[v * 4 + 2];
    out[c * 4 + 3] = tangents[v * 4 + 3];
    if (outFlags) outFlags[c] = flags[v];
  }
  return { tangents: out, flags: outFlags };
}

function runThreeTangents() {
  const geom = activeGeometry().clone();
  if (!geom.getAttribute('normal')) geom.computeVertexNormals();
  const t0 = performance.now();
  geom.computeTangents();
  const ms = performance.now() - t0;

  const tangent = geom.getAttribute('tangent');
  if (!tangent) throw new Error('three.js computeTangents() produced no tangent attribute');

  const expanded = expandPerVertex(new Float32Array(tangent.array), null);
  geom.dispose();
  return { tangents: expanded.tangents, flags: null, stats: null, ms };
}

async function runReferenceMikkTSpace() {
  const mod = await ensureMikkTSpace();
  const corner = activeGeometry().toNonIndexed();
  if (!corner.getAttribute('normal')) corner.computeVertexNormals();

  const t0 = performance.now();
  // negateSign = false keeps the library's raw handedness so w is directly
  // comparable with geomlib's B = w * cross(N, T) convention.
  computeMikkTSpaceTangents(corner, mod, false);
  const ms = performance.now() - t0;

  const tangent = corner.getAttribute('tangent');
  if (!tangent) throw new Error('Reference MikkTSpace produced no tangent attribute');
  const tangents = new Float32Array(tangent.array);
  corner.dispose();
  return { tangents, flags: null, stats: null, ms };
}

async function computeAlgorithm(id) {
  let result;
  if (id === 'swta' || id === 'mikk') result = runGeomlibAlgorithm(id);
  else if (id === 'three') result = runThreeTangents();
  else if (id === 'mikktspace') result = await runReferenceMikkTSpace();
  else throw new Error(`Unknown algorithm ${id}`);

  result.id = id;
  result.label = ALGORITHM_LABELS[id];
  state.results[id] = result;
  return result;
}

// ---------------------------------------------------------------------------
// Diff metric
// ---------------------------------------------------------------------------

function computeDiff(a, b) {
  const n = state.cornerIndex.length;
  const nrm = state.cornerGeometry.getAttribute('normal').array;

  const angles = new Float32Array(n);
  const flipped = new Uint8Array(n);

  let sum = 0, max = 0, over5 = 0, flipCount = 0, orthA = 0, orthB = 0;

  for (let c = 0; c < n; c++) {
    const i = c * 4;
    const ax = a.tangents[i], ay = a.tangents[i + 1], az = a.tangents[i + 2];
    const bx = b.tangents[i], by = b.tangents[i + 1], bz = b.tangents[i + 2];

    let dot = ax * bx + ay * by + az * bz;
    dot = Math.max(-1, Math.min(1, dot));
    const deg = (Math.acos(dot) * 180) / Math.PI;
    angles[c] = deg;
    sum += deg;
    if (deg > max) max = deg;
    if (deg > 5) over5++;

    if (a.tangents[i + 3] * b.tangents[i + 3] < 0) {
      flipped[c] = 1;
      flipCount++;
    }

    // Orthogonality residual against the corner normal. cornerGeometry is
    // already per-corner, so it is indexed by c rather than the vertex id.
    const nx = nrm[c * 3], ny = nrm[c * 3 + 1], nz = nrm[c * 3 + 2];
    orthA = Math.max(orthA, Math.abs(ax * nx + ay * ny + az * nz));
    orthB = Math.max(orthB, Math.abs(bx * nx + by * ny + bz * nz));
  }

  const sorted = Float32Array.from(angles).sort();
  return {
    angles,
    flipped,
    mean: n ? sum / n : 0,
    median: n ? sorted[n >> 1] : 0,
    p95: n ? sorted[Math.min(n - 1, Math.floor(n * 0.95))] : 0,
    max,
    over5: n ? (over5 / n) * 100 : 0,
    flipPct: n ? (flipCount / n) * 100 : 0,
    flipCount,
    orthA,
    orthB,
    cornerCount: n,
  };
}

function countFlags(flags) {
  let seam = 0, degenerate = 0, zeroUv = 0;
  const n = flags.length;
  for (let c = 0; c < n; c++) {
    if (flags[c] & TANGENT_FLAG_SEAM) seam++;
    if (flags[c] & TANGENT_FLAG_DEGENERATE) degenerate++;
    if (flags[c] & TANGENT_FLAG_ZERO_UV) zeroUv++;
  }
  return { seam, degenerate, zeroUv, n };
}

function renderStats(diff, a, b) {
  const el = $('stats');
  if (!diff) {
    el.innerHTML = '<div class="empty">Compute two algorithms to see the diff.</div>';
    return;
  }

  const row = (label, value, cls = '') =>
    `<div class="stat-row"><span>${label}</span><span class="${cls}">${value}</span></div>`;

  let flagRows = '';
  let hint = '';
  if (a.flags) {
    const f = countFlags(a.flags);
    const pct = (v) => `${((v / f.n) * 100).toFixed(2)} %`;
    flagRows =
      row('Seam corners (A)', pct(f.seam), f.seam ? 'warn' : '') +
      row('Degenerate corners (A)', pct(f.degenerate), f.degenerate ? 'warn' : '') +
      row('Zero-UV corners (A)', pct(f.zeroUv), f.zeroUv ? 'warn' : '');
    // A high zero-UV ratio almost always means the mesh arrived as a triangle
    // soup (e.g. STL), so no two triangles share a vertex and UVs degenerate.
    if (f.zeroUv / f.n > 0.5) {
      hint = '<p class="hint" style="margin-top:8px">Over half the corners have zero ' +
             'UV area. This usually means the mesh is a triangle soup with no shared ' +
             'vertices (STL), so UV charts have no connectivity. Welding vertices or ' +
             'using a UV-mapped format (OBJ/glTF) gives meaningful tangents.</p>';
    }
  }

  el.innerHTML =
    row('Corner mean', `${diff.mean.toFixed(3)}°`, diff.mean > 5 ? 'warn' : '') +
    row('Corner median', `${diff.median.toFixed(3)}°`) +
    row('Corner p95', `${diff.p95.toFixed(3)}°`, diff.p95 > 5 ? 'warn' : '') +
    row('Corner max', `${diff.max.toFixed(3)}°`, diff.max > 15 ? 'warn' : '') +
    row('> 5°', `${diff.over5.toFixed(2)} %`, diff.over5 > 1 ? 'warn' : '') +
    row('Handedness flips', `${diff.flipPct.toFixed(2)} %`, diff.flipCount ? 'warn' : '') +
    row('|T·N| max (A)', diff.orthA.toExponential(1)) +
    row('|T·N| max (B)', diff.orthB.toExponential(1)) +
    flagRows +
    (a.ms !== undefined ? row(`A time · ${a.label}`, formatMs(a.ms)) : '') +
    (b.ms !== undefined ? row(`B time · ${b.label}`, formatMs(b.ms)) : '') +
    hint;
}

// ---------------------------------------------------------------------------
// Colormap
// ---------------------------------------------------------------------------

// Colormap stops, identical to the CSS legend gradient so the bar is truthful.
// Hex values are sRGB; convert to the renderer's linear working space because
// three treats vertex colors as linear. The low end is a light neutral grey so
// a cold (0 deg) heatmap still reads as a solid object against the dark scene,
// rather than vanishing into the background.
const HEATMAP_STOPS = [
  [0.00, 0xd9dee6],
  [0.10, 0xa9b6d6],
  [0.22, 0x7d6bd6],
  [0.36, 0x3f7fd6],
  [0.50, 0x23b0a8],
  [0.64, 0x86c73f],
  [0.78, 0xf3d23c],
  [0.90, 0xf08a2c],
  [1.00, 0xd63b2f],
].map(([t, hex]) => [t, [(hex >> 16) & 255, (hex >> 8) & 255, hex & 255]]);

function srgbToLinear(c) {
  const s = c / 255;
  return s <= 0.04045 ? s / 12.92 : Math.pow((s + 0.055) / 1.055, 2.4);
}

// Sample the heatmap ramp at s in [0,1], returning linear RGB in `out`.
function heatmapColor(s, out) {
  s = Math.max(0, Math.min(1, s));
  let i = 0;
  while (i < HEATMAP_STOPS.length - 2 && s > HEATMAP_STOPS[i + 1][0]) i++;
  const [t0, c0] = HEATMAP_STOPS[i];
  const [t1, c1] = HEATMAP_STOPS[i + 1];
  const f = t1 > t0 ? Math.max(0, Math.min(1, (s - t0) / (t1 - t0))) : 0;
  for (let k = 0; k < 3; k++) {
    out[k] = srgbToLinear(c0[k] + (c1[k] - c0[k]) * f);
  }
  return out;
}

// ---------------------------------------------------------------------------
// Scene graph
// ---------------------------------------------------------------------------

function makeMaterial() {
  switch (state.materialMode) {
    case 'normal':
      return new THREE.MeshStandardMaterial({
        color: 0x6b7280,
        metalness: 0.0,
        roughness: 0.5,
        normalMap: normalTexture,
        normalScale: new THREE.Vector2(state.normalScale, state.normalScale),
        side: THREE.DoubleSide,
      });
    case 'anisotropy':
      return new THREE.MeshPhysicalMaterial({
        color: 0xcfd6e0,
        metalness: 0.7,
        roughness: 0.35,
        anisotropy: 1.0,
        anisotropyRotation: 0.0,
        side: THREE.DoubleSide,
      });
    case 'matcap':
      return new THREE.MeshMatcapMaterial({ matcap: matcapTexture, side: THREE.DoubleSide });
    default:
      return new THREE.MeshStandardMaterial({
        map: checkerTexture, metalness: 0.0, roughness: 0.8, side: THREE.DoubleSide,
      });
  }
}

function rotateAboutNormal(tangents, normals, angle) {
  const c = Math.cos(angle), s = Math.sin(angle);
  // tangents are vec4 (stride 4), normals are vec3 (stride 3).
  for (let i = 0, n = 0; i < tangents.length; i += 4, n += 3) {
    const nx = normals[n], ny = normals[n + 1], nz = normals[n + 2];
    const tx = tangents[i], ty = tangents[i + 1], tz = tangents[i + 2];
    const cx = ny * tz - nz * ty;
    const cy = nz * tx - nx * tz;
    const cz = nx * ty - ny * tx;
    tangents[i + 0] = tx * c + cx * s;
    tangents[i + 1] = ty * c + cy * s;
    tangents[i + 2] = tz * c + cz * s;
  }
}

function buildAlgorithmGeometry(result, { rotatedTangents = null } = {}) {
  const g = new THREE.BufferGeometry();
  const corner = state.cornerGeometry;

  g.setAttribute('position', corner.getAttribute('position').clone());
  const nrm = corner.getAttribute('normal');
  if (nrm) g.setAttribute('normal', nrm.clone());
  const uv = corner.getAttribute('uv');
  if (uv) g.setAttribute('uv', uv.clone());

  const tangents = rotatedTangents
    ? new Float32Array(rotatedTangents)
    : new Float32Array(result.tangents);
  g.setAttribute('tangent', new THREE.BufferAttribute(tangents, 4));
  return g;
}

// B's tangents with the manual stress rotation applied. This single source of
// truth feeds the diff, the B mesh, and the glyphs, so the rotation slider is a
// real calibration: it injects a known angular error and you can see how much
// of it a given shading mode and heatmap range actually reveal.
function bTangents() {
  const b = state.results[state.algorithmB];
  if (!b) return null;
  const t = new Float32Array(b.tangents);
  if (state.rotateB > 0) {
    rotateAboutNormal(t, state.cornerGeometry.getAttribute('normal').array,
                     (state.rotateB * Math.PI) / 180);
  }
  return t;
}

// A lightweight stand-in for B once the rotation is applied.
function effectiveB() {
  const b = state.results[state.algorithmB];
  if (!b) return null;
  return { ...b, tangents: bTangents() };
}

function applyViewColors(geometry, result) {
  const count = geometry.getAttribute('position').count;

  if (state.view === 'diff' && state.diff) {
    const colors = new Float32Array(count * 3);
    const range = state.heatmapRange;
    const rgb = [0, 0, 0];
    // Linear-space magenta for the categorical handedness-flip marker. It is
    // deliberately outside the heatmap ramp so a flip never reads as "max angle".
    const flipR = srgbToLinear(255), flipG = srgbToLinear(40), flipB = srgbToLinear(255);
    for (let c = 0; c < count; c++) {
      if (state.diff.flipped[c]) {
        colors[c * 3] = flipR;
        colors[c * 3 + 1] = flipG;
        colors[c * 3 + 2] = flipB;
      } else {
        heatmapColor(state.diff.angles[c] / range, rgb);
        colors[c * 3] = rgb[0];
        colors[c * 3 + 1] = rgb[1];
        colors[c * 3 + 2] = rgb[2];
      }
    }
    geometry.setAttribute('color', new THREE.BufferAttribute(colors, 3));
    return;
  }

  if (state.view === 'tangent') {
    const colors = new Float32Array(count * 3);
    const t = result.tangents;
    // Encode the unit direction as sRGB then linearize, so the ramp reads the
    // same as any other color in the scene. Handedness dims it.
    for (let c = 0; c < count; c++) {
      const w = t[c * 4 + 3] >= 0 ? 1.0 : 0.55;
      colors[c * 3] = srgbToLinear((t[c * 4] * 0.5 + 0.5) * 255) * w;
      colors[c * 3 + 1] = srgbToLinear((t[c * 4 + 1] * 0.5 + 0.5) * 255) * w;
      colors[c * 3 + 2] = srgbToLinear((t[c * 4 + 2] * 0.5 + 0.5) * 255) * w;
    }
    geometry.setAttribute('color', new THREE.BufferAttribute(colors, 3));
  }
}

function disposeObject(obj) {
  if (!obj) return;
  scene.remove(obj);
  obj.geometry?.dispose();
  if (Array.isArray(obj.material)) obj.material.forEach((m) => m.dispose());
  else obj.material?.dispose();
}

function setLayers(obj, which) {
  if (which === 'both') obj.layers.enableAll();
  else obj.layers.set(which === 'a' ? LAYER_A : LAYER_B);
}

function buildMeshFor(result, which, { rotatedTangents = null, wireframe = false } = {}) {
  const geometry = buildAlgorithmGeometry(result, { rotatedTangents });
  applyViewColors(geometry, result);

  let material;
  if (wireframe) {
    // Overlay of two A/B views: a wireframe on top keeps both fields visible
    // without z-fighting.
    material = new THREE.MeshBasicMaterial({
      color: 0xf08fff, wireframe: true, transparent: true, opacity: 0.85,
    });
  } else if (state.view === 'diff' || state.view === 'tangent') {
    material = new THREE.MeshBasicMaterial({ vertexColors: true, side: THREE.DoubleSide });
  } else {
    material = makeMaterial();
  }

  const mesh = new THREE.Mesh(geometry, material);
  setLayers(mesh, which);
  return mesh;
}

function rebuildSceneGraph() {
  disposeObject(state.meshA);
  disposeObject(state.meshB);
  disposeObject(state.glyphs);
  disposeObject(state.seamOverlay);
  state.meshA = state.meshB = state.glyphs = state.seamOverlay = null;

  if (!state.cornerGeometry) {
    updatePaneLabels();
    return;
  }

  const a = state.results[state.algorithmA];
  const b = state.results[state.algorithmB];
  const bRotated = bTangents();

  if (state.view === 'diff') {
    // One integrated surface: the per-corner heatmap already summarises both
    // algorithms, so an A/B overlay would only obscure it. It goes on every
    // layer so it fills both panes when split.
    if (a) {
      state.meshA = buildMeshFor(a, 'both');
      scene.add(state.meshA);
    }
  } else {
    // Tangent RGB and Shaded both want a genuine A/B comparison, so A and B
    // occupy their own layers and the split/overlay choice is meaningful.
    if (a) {
      state.meshA = buildMeshFor(a, 'a');
      scene.add(state.meshA);
    }
    if (b) {
      const overlay = state.layout === 'overlay';
      state.meshB = buildMeshFor({ ...b, tangents: bRotated }, 'b', { wireframe: overlay });
      scene.add(state.meshB);
    }
  }

  if (state.showGlyphs && a && b) buildGlyphs(a, { ...b, tangents: bRotated });
  if (state.showSeams) buildSeamOverlay();

  updatePaneLabels();
}

function updatePaneLabels() {
  const split = state.layout === 'split';
  // The diff heatmap is one integrated surface that summarises both
  // algorithms, so a side-by-side layout would just duplicate it. Only the
  // A-vs-B views support splitting.
  const showLabels = split && state.view !== 'diff';

  $('pane-a').hidden = !showLabels;
  $('pane-b').hidden = !showLabels;
  $('divider').hidden = !showLabels;

  if (showLabels) {
    $('pane-a').textContent = `A · ${ALGORITHM_LABELS[state.algorithmA]}`;
    $('pane-b').textContent = `B · ${ALGORITHM_LABELS[state.algorithmB]}`;
  }

  const hud = $('hud');
  if (state.view === 'diff') {
    hud.textContent = `Diff heatmap · A = ${ALGORITHM_LABELS[state.algorithmA]} · B = ${ALGORITHM_LABELS[state.algorithmB]}`;
  } else if (state.view === 'tangent') {
    hud.textContent = 'Tangent direction → RGB (handedness dims the color)';
  } else {
    hud.textContent = `Shading: ${state.materialMode}`;
  }
}

// Keep the layout control honest: the diff is a single surface, so splitting
// only makes sense for the A-vs-B views.
function updateLayoutAvailability() {
  const select = $('sel-layout');
  const diff = state.view === 'diff';
  select.disabled = diff;
  if (diff && state.layout === 'split') {
    state.layout = 'overlay';
    select.value = 'overlay';
  }
}

function buildGlyphs(a, b) {
  const corner = state.cornerGeometry;
  const pos = corner.getAttribute('position').array;
  const nrm = corner.getAttribute('normal').array;
  const n = state.cornerIndex.length;

  const stride = Math.max(1, Math.floor(n / 4000));
  corner.computeBoundingBox();
  const size = corner.boundingBox.getSize(new THREE.Vector3()).length() || 1;
  const len = size * 0.03;
  const lift = size * 1e-4;

  const posArr = [];
  const colArr = [];
  const aColor = [0.3, 0.95, 1.0];
  const bColor = [1.0, 0.45, 0.95];

  for (let c = 0; c < n; c += stride) {
    const px = pos[c * 3] + nrm[c * 3] * lift;
    const py = pos[c * 3 + 1] + nrm[c * 3 + 1] * lift;
    const pz = pos[c * 3 + 2] + nrm[c * 3 + 2] * lift;

    for (const [t, color] of [[a.tangents, aColor], [b.tangents, bColor]]) {
      posArr.push(px, py, pz,
                  px + t[c * 4] * len,
                  py + t[c * 4 + 1] * len,
                  pz + t[c * 4 + 2] * len);
      colArr.push(color[0], color[1], color[2], color[0], color[1], color[2]);
    }
  }

  const geom = new THREE.BufferGeometry();
  geom.setAttribute('position', new THREE.Float32BufferAttribute(posArr, 3));
  geom.setAttribute('color', new THREE.Float32BufferAttribute(colArr, 3));
  const mat = new THREE.LineBasicMaterial({ vertexColors: true });
  state.glyphs = new THREE.LineSegments(geom, mat);
  state.glyphs.layers.enableAll();
  state.glyphs.renderOrder = 3;
  scene.add(state.glyphs);
}

function buildSeamOverlay() {
  const a = state.results[state.algorithmA];
  if (!a || !a.flags) return;

  const pos = state.cornerGeometry.getAttribute('position').array;
  const n = state.cornerIndex.length;

  state.cornerGeometry.computeBoundingBox();
  const size = state.cornerGeometry.boundingBox.getSize(new THREE.Vector3()).length() || 1;
  const s = size * 0.004;

  const points = [];
  const colors = [];

  for (let c = 0; c < n; c++) {
    const f = a.flags[c];
    let color = null;
    if (f & TANGENT_FLAG_SEAM) color = [1.0, 0.85, 0.2];
    else if (f & TANGENT_FLAG_DEGENERATE) color = [0.5, 0.5, 1.0];
    else if (f & TANGENT_FLAG_ZERO_UV) color = [0.9, 0.5, 0.2];
    if (!color) continue;

    const x = pos[c * 3], y = pos[c * 3 + 1], z = pos[c * 3 + 2];
    points.push(x - s, y, z, x + s, y, z,
                x, y - s, z, x, y + s, z,
                x, y, z - s, x, y, z + s);
    for (let i = 0; i < 6; i++) colors.push(color[0], color[1], color[2]);
  }

  if (!points.length) return;

  const geom = new THREE.BufferGeometry();
  geom.setAttribute('position', new THREE.Float32BufferAttribute(points, 3));
  geom.setAttribute('color', new THREE.Float32BufferAttribute(colors, 3));
  const mat = new THREE.PointsMaterial({ size: s * 1.5, vertexColors: true, sizeAttenuation: true });
  state.seamOverlay = new THREE.Points(geom, mat);
  state.seamOverlay.layers.enableAll();
  state.seamOverlay.renderOrder = 4;
  scene.add(state.seamOverlay);
}

// ---------------------------------------------------------------------------
// Orchestration
// ---------------------------------------------------------------------------

async function recompute() {
  if (!state.source) return;

  // Coalesce overlapping requests (e.g. rapid dropdown changes) into one run.
  if (recomputing) {
    pendingRecompute = true;
    return;
  }

  recomputing = true;
  setBusy(true, 'Computing tangents…');
  try {
    const geom = activeGeometry();
    if (!hasUvs(geom)) {
      state.results = {};
      state.diff = null;
      updateUvBanner();
      renderStats(null);
      updatePaneLabels();
      setStatus('No UVs — parameterize to compute tangents');
      return;
    }

    state.results = {};
    state.diff = null;

    if (!geom.getAttribute('normal')) geom.computeVertexNormals();

    const [a, b] = await Promise.all([
      computeAlgorithm(state.algorithmA),
      computeAlgorithm(state.algorithmB),
    ]);

    state.diff = computeDiff(a, effectiveB());
    $('legend-max').textContent = `${state.heatmapRange}°`;
    renderStats(state.diff, a, b);
    rebuildSceneGraph();
    setStatus(`Ready · ${state.diff.cornerCount.toLocaleString()} corners`);
  } catch (error) {
    console.error(error);
    setStatus(error.message, true);
  } finally {
    recomputing = false;
    setBusy(false);
    if (pendingRecompute) {
      pendingRecompute = false;
      recompute();
    }
  }
}

function refreshViews() {
  if (!state.diff) {
    updatePaneLabels();
    return;
  }
  $('legend-max').textContent = `${state.heatmapRange}°`;
  rebuildSceneGraph();
}

// ---------------------------------------------------------------------------
// UV synthesis
// ---------------------------------------------------------------------------

async function synthesizeUvs() {
  if (!state.source || recomputing) return;

  setBusy(true, 'Parameterizing mesh…');
  try {
    const geom = activeGeometry();
    const pos = geom.getAttribute('position').array;
    const normals = geom.getAttribute('normal');
    const idx = geom.getIndex().array;

    const mesh = state.geomlib.createMeshFromArrays(
      pos, normals ? normals.array : [], [], idx);
    if (!mesh) throw new Error('geomlib could not build the mesh');

    let uvs;
    let ms;
    try {
      const method = parseInt($('sel-param').value, 10);
      const t0 = performance.now();
      if (!state.geomlib.parameterizeMesh(mesh, method, DEFAULT_BOUNDARY, 20)) {
        throw new Error('parameterization failed');
      }
      ms = performance.now() - t0;
      uvs = mesh.getUVs();
    } finally {
      mesh.delete();
    }

    if (uvs.length !== pos.length / 3 * 2) {
      throw new Error('parameterization returned an unexpected number of UVs');
    }

    // Replace the base geometry with a UV-bearing copy at the same positions.
    // Free the stale active clone and the old base first so refreshActive()
    // starts from a clean slate.
    const withUv = state.source.baseGeometry.clone();
    withUv.setAttribute('uv', new THREE.Float32BufferAttribute(new Float32Array(uvs), 2));
    if (state.activeOwned) {
      state.activeOwned.dispose();
      state.activeOwned = null;
    }
    const oldBase = state.source.baseGeometry;
    state.source.baseGeometry = withUv;
    oldBase.dispose();
    state.uvSynthesized = true;

    refreshActive();
    buildCornerIndex();
    updateMeshInfo();
    updateUvBanner();
    setStatus(`Parameterized in ${formatMs(ms)}`);
    await recompute();
  } catch (error) {
    console.error(error);
    setBanner(error.message, true);
    setStatus(error.message, true);
  } finally {
    setBusy(false);
  }
}

// ---------------------------------------------------------------------------
// Samples — deliberately awkward cases for tangent generation
// ---------------------------------------------------------------------------

async function loadSample(key) {
  const sample = samples[key];
  if (!sample) return;
  try {
    state.uvSynthesized = false;
    $('sample-hint').textContent = sample.hint;
    setSource(sample.build(), { flipV: false });
    // A sample may have no UV layout at all (e.g. an icosphere); synthesize one
    // so the comparison is immediately usable.
    if (!hasUvs(activeGeometry())) {
      await synthesizeUvs();
    } else {
      await recompute();
    }
  } catch (error) {
    console.error(error);
    setBanner(error.message, true);
  }
}

// Attach per-vertex normals derived from the analytic surface when the geometry
// does not provide them, so both algorithms see consistent input.
function ensureSmoothNormals(geometry) {
  if (!geometry.getAttribute('normal')) geometry.computeVertexNormals();
  return geometry;
}

const samples = {
  // A high-resolution UV sphere: the poles are convergent UV singularities
  // where many triangles share a single uv coordinate, and the seam is a
  // duplicated column. This is the textbook hard case for tangent frames.
  'sphere-tess': {
    hint: 'UV sphere: convergent UV poles and a duplicated seam column. ' +
          'Watch the poles, where every triangle collapses to a single UV point.',
    build: () => ensureSmoothNormals(new THREE.SphereGeometry(1, 96, 64)),
  },

  // An icosphere has no UVs in three's builder, and it is non-indexed. Weld
  // its vertices first so it is a connected manifold that UV charts can
  // actually be laid out on; otherwise parameterization sees a triangle soup.
  icosphere: {
    hint: 'Welded icosphere with synthesized UVs (no UV layout exists for this ' +
          'topology). Nearly uniform triangles make algorithmic differences clear.',
    build: () => ensureSmoothNormals(
      mergeVertices(new THREE.IcosahedronGeometry(1, 3), 1e-6)),
  },

  // A cylinder triangulates its caps as fans around a centre vertex, and the
  // side/cap boundary is a UV discontinuity. Tangents at the rim are ambiguous.
  'cylinder-caps': {
    hint: 'Cylinder: fan-triangulated caps meet the side wall at a UV ' +
          'discontinuity, so tangents along the rim are genuinely ambiguous.',
    build: () => ensureSmoothNormals(new THREE.CylinderGeometry(0.6, 0.6, 1.4, 64, 1, false)),
  },

  // Two mirrored UV charts across a shared edge. A tangent algorithm that
  // averages without separating orientation gets the handedness wrong here.
  'mirrored-uv': {
    hint: 'Mirrored UV charts sharing an edge: the left half is uv-mirrored. ' +
          'Handedness must flip between the charts, which naive averaging breaks.',
    build: buildMirroredUvPlane,
  },

  // A UV frame that rotates across the surface (a twist), on a curved mesh.
  // Around a single vertex the incident faces then disagree about the u
  // direction, which is the case that separates angle-weighted normalized
  // accumulation (geomlib) from raw magnitude-weighted accumulation
  // (three.js) most clearly.
  'uv-twist': {
    hint: 'Twisted UV frame: the UV u axis rotates across the surface, so the ' +
          'faces around each vertex disagree about the tangent direction. ' +
          'This is where accumulation weighting actually matters.',
    build: buildUvTwistGrid,
  },
};

// A curved grid whose UV mapping is exponentially compressed *and* twisted, so
// both the UV scale and the UV direction vary between neighbouring faces.
function buildUvTwistGrid() {
  const N = 64;
  const positions = [];
  const uvs = [];
  const indices = [];
  const k = 2.2; // texel-density ratio e^k across the sheet
  const twist = 1.2; // radians of UV rotation across the sheet
  const remap = (t) => (Math.exp(k * t) - 1) / (Math.exp(k) - 1);
  for (let y = 0; y <= N; y++) {
    for (let x = 0; x <= N; x++) {
      const u = x / N, v = y / N;
      positions.push(u * 2 - 1, v * 2 - 1,
                     0.20 * Math.sin(u * Math.PI * 2.5) * Math.cos(v * Math.PI * 2));
      // Compress u and rotate the (u,v) frame by an amount that grows with u.
      const s = remap(u);
      const a = twist * u;
      const du = s * Math.cos(a) - v * Math.sin(a);
      const dv = s * Math.sin(a) + v * Math.cos(a);
      uvs.push(du, dv);
    }
  }
  const idx = (x, y) => y * (N + 1) + x;
  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      const a = idx(x, y), b = idx(x + 1, y), c = idx(x + 1, y + 1), d = idx(x, y + 1);
      indices.push(a, b, c, a, c, d);
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  g.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  g.setIndex(indices);
  return ensureSmoothNormals(g);
}

// A plane split into two charts whose UVs mirror across the shared x = 0 edge.
// Non-indexed output means the seam vertices are duplicated, so each side can
// carry the opposite handedness.
function buildMirroredUvPlane() {
  const N = 40;
  const positions = [];
  const uvs = [];
  const indices = [];
  for (let y = 0; y <= N; y++) {
    for (let x = 0; x <= N; x++) {
      const u = x / N, v = y / N;
      const px = u * 2 - 1;
      const py = v * 2 - 1;
      const pz = 0.12 * Math.sin((u - 0.5) * Math.PI * 3);
      positions.push(px, py, pz);
      // Mirror u on the right half: the two charts wind oppositely.
      const uu = u > 0.5 ? 1 - u : u;
      uvs.push(uu, v);
    }
  }
  const idx = (x, y) => y * (N + 1) + x;
  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      const a = idx(x, y), b = idx(x + 1, y), c = idx(x + 1, y + 1), d = idx(x, y + 1);
      indices.push(a, b, c, a, c, d);
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  g.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  g.setIndex(indices);
  return ensureSmoothNormals(g);
}

// ---------------------------------------------------------------------------
// File handling
// ---------------------------------------------------------------------------

async function handleFile(file) {
  const ext = file.name.split('.').pop().toLowerCase();
  if (!SUPPORTED_EXTENSIONS.includes(ext)) {
    setBanner(`Unsupported format ".${ext}". Use one of: ${SUPPORTED_EXTENSIONS.join(', ')}`, true);
    return;
  }

  setBusy(true, `Loading ${file.name}…`);
  try {
    const { geometry, flipV } = await loadMeshFromFile(file);
    setSource(geometry, { flipV });
    setStatus(`Loaded ${file.name}`);
    // Only the glTF convention note is file-specific; anything else (notably
    // the "no UVs" notice) comes from updateUvBanner via setSource.
    if (flipV) {
      setBanner('glTF UVs follow a flipped V axis relative to the OBJ/FBX convention, so the ' +
                'toggle is on by default. Turn it off to compare against a glTF-authored tangent set.');
    }
    await recompute();
  } catch (error) {
    console.error(error);
    setBanner(error.message, true);
    setStatus(error.message, true);
  } finally {
    setBusy(false);
  }
}

// ---------------------------------------------------------------------------
// UI wiring
// ---------------------------------------------------------------------------

function setupUi() {
  const dropzone = $('dropzone');
  const fileInput = $('file-input');

  dropzone.addEventListener('click', () => fileInput.click());
  dropzone.addEventListener('keydown', (e) => {
    if (e.key === 'Enter' || e.key === ' ') {
      e.preventDefault();
      fileInput.click();
    }
  });

  fileInput.addEventListener('change', async (e) => {
    const file = e.target.files?.[0];
    if (file) await handleFile(file);
    e.target.value = '';
  });

  ['dragenter', 'dragover'].forEach((type) => {
    dropzone.addEventListener(type, (e) => {
      e.preventDefault();
      dropzone.classList.add('dragover');
    });
  });
  ['dragleave', 'dragend'].forEach((type) => {
    dropzone.addEventListener(type, () => dropzone.classList.remove('dragover'));
  });
  dropzone.addEventListener('drop', async (e) => {
    e.preventDefault();
    dropzone.classList.remove('dragover');
    const file = e.dataTransfer?.files?.[0];
    if (file) await handleFile(file);
  });

  const wrap = $('canvas-wrap');
  wrap.addEventListener('dragover', (e) => e.preventDefault());
  wrap.addEventListener('drop', async (e) => {
    e.preventDefault();
    const file = e.dataTransfer?.files?.[0];
    if (file) await handleFile(file);
  });

  $('sel-sample').addEventListener('change', (e) => loadSample(e.target.value));

  $('chk-flip-v').addEventListener('change', async (e) => {
    if (!state.source) return;
    state.flipV = e.target.checked;
    refreshActive();
    buildCornerIndex();
    await recompute();
  });

  $('btn-param').addEventListener('click', synthesizeUvs);
  $('btn-split-seams').addEventListener('click', splitSeamsNow);

  $('sel-alg-a').addEventListener('change', async (e) => {
    state.algorithmA = e.target.value;
    await recompute();
  });
  $('sel-alg-b').addEventListener('change', async (e) => {
    state.algorithmB = e.target.value;
    await recompute();
  });

  document.querySelectorAll('.seg button').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.seg button').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.view = btn.dataset.view;
      updateLayoutAvailability();
      updateCameraAspect();
      refreshViews();
    });
  });

  $('sel-layout').addEventListener('change', (e) => {
    state.layout = e.target.value;
    updateCameraAspect();
    refreshViews();
  });

  $('chk-glyphs').addEventListener('change', (e) => {
    state.showGlyphs = e.target.checked;
    refreshViews();
  });

  $('chk-seams').addEventListener('change', (e) => {
    state.showSeams = e.target.checked;
    refreshViews();
  });

  $('rng-range').addEventListener('input', (e) => {
    state.heatmapRange = parseInt(e.target.value, 10);
    $('range-val').textContent = `${state.heatmapRange}°`;
    refreshViews();
  });

  $('sel-material').addEventListener('change', (e) => {
    state.materialMode = e.target.value;
    refreshViews();
  });

  $('rng-nscale').addEventListener('input', (e) => {
    state.normalScale = parseFloat(e.target.value);
    $('nscale-val').textContent = state.normalScale.toFixed(1);
    if (state.materialMode === 'normal') refreshViews();
  });

  $('rng-rotb').addEventListener('input', (e) => {
    state.rotateB = parseInt(e.target.value, 10);
    $('rotb-val').textContent = `${state.rotateB}°`;
    // The rotation changes B's actual tangents, so the diff must be redone.
    const a = state.results[state.algorithmA];
    const b = state.results[state.algorithmB];
    if (a && b) {
      state.diff = computeDiff(a, effectiveB());
      renderStats(state.diff, a, b);
    }
    refreshViews();
  });
}

// ---------------------------------------------------------------------------
// Init
// ---------------------------------------------------------------------------

async function init() {
  try {
    initThree();
    setupUi();
    updateLayoutAvailability();

    state.geomlib = await loadGeomlib();
    console.log('Geomlib wasm ready');

    showLoading(false);
    loadSample('sphere-tess');
  } catch (error) {
    console.error(error);
    setStatus(`Failed to start: ${error.message}`, true);
    showLoading(false);
  }
}

init();
