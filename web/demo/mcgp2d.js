// 2D Monte Carlo PDE demo: draw closed polylines, mark edges Dirichlet (fixed
// u) or Neumann (prescribed flux), and watch walk on circles converge.
// Solves -Δu = f with geomlib's mcgp2d solver compiled to WebAssembly; every
// frame adds a few walks to a chunk of pixels and the running mean is shown.

const canvas = document.getElementById('plot');
const ctx = canvas.getContext('2d');
const $ = (id) => document.getElementById(id);

const WALKS_PER_PASS = 4;
const FRAME_BUDGET_MS = 28;
const PICK_RADIUS_PX = 8;
const ISO_MIN_WALKS = 64; // below this, isolines mostly trace noise

let geomlib = null;

// ---------------------------------------------------------------------------
// Scene: loops of vertices; edge i joins vertex i and i + 1 (cyclic).
// edge = { type: 'D' | 'N', value } (value is u for D, outward flux for N).
// ---------------------------------------------------------------------------

let loops = [];
let selected = null; // { loop, edge }
let drawing = null;  // array of [x, y] while drawing a loop
let source = 0;

const view = { w: canvas.width, h: canvas.height };
const toWorld = (px, py) => [(px / view.w) * 2 - 1, 1 - (py / view.h) * 2];
const toPx = (x, y) => [((x + 1) / 2) * view.w, ((1 - y) / 2) * view.h];

function circle(r, n, cx = 0, cy = 0) {
  const pts = [];
  for (let i = 0; i < n; ++i) {
    const a = (2 * Math.PI * i) / n;
    pts.push([cx + r * Math.cos(a), cy + r * Math.sin(a)]);
  }
  return pts;
}

function makeLoop(pts, edgeFn) {
  return { pts, edges: pts.map((_, i) => edgeFn(i)) };
}

const PRESETS = {
  plate: () => [
    makeLoop([[-0.8, -0.8], [0.8, -0.8], [0.8, 0.8], [-0.8, 0.8]],
      (i) => [{ type: 'N', value: 0 }, { type: 'D', value: -1 }, { type: 'N', value: 0 }, { type: 'D', value: 1 }][i]),
  ],
  annulus: () => [
    makeLoop(circle(0.85, 48), () => ({ type: 'D', value: 0 })),
    makeLoop(circle(0.3, 24, 0.1, 0.05), () => ({ type: 'D', value: 1 })),
  ],
  notch: () => [
    makeLoop([[-0.8, -0.8], [0.8, -0.8], [0.8, 0.8], [0.1, 0.8], [0.1, -0.1], [-0.1, -0.1], [-0.1, 0.8], [-0.8, 0.8]],
      (i) => (i === 1 ? { type: 'D', value: -1 } : i === 7 ? { type: 'D', value: 1 } : { type: 'N', value: 0 })),
  ],
};

function signedArea(pts) {
  let a = 0;
  for (let i = 0; i < pts.length; ++i) {
    const [x0, y0] = pts[i], [x1, y1] = pts[(i + 1) % pts.length];
    a += x0 * y1 - x1 * y0;
  }
  return a / 2;
}

function pointInPolygon([px, py], pts) {
  let inside = false;
  for (let i = 0, j = pts.length - 1; i < pts.length; j = i++) {
    const [xi, yi] = pts[i], [xj, yj] = pts[j];
    if ((yi > py) !== (yj > py) && px < ((xj - xi) * (py - yi)) / (yj - yi) + xi) inside = !inside;
  }
  return inside;
}

// Neumann normals point out of the domain only if the domain lies to the left
// of each edge: outer loops counter-clockwise, holes (odd nesting) clockwise.
function orientLoops() {
  for (const L of loops) {
    const depth = loops.filter((o) => o !== L && pointInPolygon(L.pts[0], o.pts)).length;
    const wantCCW = depth % 2 === 0;
    if ((signedArea(L.pts) > 0) !== wantCCW) {
      // Reverse vertices; edge i (v_i -> v_i+1) becomes edge n-2-i, keep data.
      const n = L.pts.length;
      L.pts.reverse();
      const old = L.edges.slice();
      for (let i = 0; i < n; ++i) L.edges[i] = old[(2 * n - 2 - i) % n];
      if (selected && selected.loop === L) selected.edge = (2 * n - 2 - selected.edge) % n;
    }
  }
}

// Flatten into the binding's input. Every edge gets its own two vertices, so
// a Dirichlet value is constant along its edge.
function buildInput() {
  const vertices = [], values = [], dirichlet = [], neumann = [], flux = [], all = [];
  for (const L of loops) {
    const n = L.pts.length;
    for (let i = 0; i < n; ++i) {
      const a = L.pts[i], b = L.pts[(i + 1) % n], e = L.edges[i];
      const k = vertices.length / 2;
      vertices.push(a[0], a[1], b[0], b[1]);
      values.push(e.type === 'D' ? e.value : 0, e.type === 'D' ? e.value : 0);
      all.push(k, k + 1);
      if (e.type === 'D') dirichlet.push(k, k + 1);
      else { neumann.push(k, k + 1); flux.push(e.value); }
    }
  }
  return { vertices, values, dirichlet, neumann, flux, all };
}

// ---------------------------------------------------------------------------
// Progressive solver state
// ---------------------------------------------------------------------------

let res = 128;
let input = null;
let interior = null;   // Float32Array of pixel-centre coordinates (x, y, ...)
let pixelOf = null;    // interior index -> pixel index
let mean = null, sum = null, err2 = null, passes = null;
let cursor = 0, passCount = 0, totalWalks = 0, walkTime = 0;
let paused = false;
let gradient = null;   // { pts: [...], g: Float32Array }
let gradPending = false;
let status = '';

function resetSolve() {
  orientLoops();
  input = buildInput();
  gradient = null;
  gradPending = $('showGrad').checked;
  cursor = 0; passCount = 0; totalWalks = 0; walkTime = 0;
  const pts = new Float32Array(2 * res * res);
  for (let j = 0; j < res; ++j)
    for (let i = 0; i < res; ++i) {
      pts[2 * (j * res + i)] = ((i + 0.5) / res) * 2 - 1;
      pts[2 * (j * res + i) + 1] = 1 - ((j + 0.5) / res) * 2;
    }
  mean = new Float32Array(res * res).fill(NaN);
  sum = new Float64Array(res * res);
  err2 = new Float64Array(res * res);
  passes = new Uint32Array(res * res);
  interior = null;
  status = '';
  if (!geomlib || loops.length === 0) { status = 'Draw a closed loop or pick a preset.'; return; }
  if (input.dirichlet.length === 0) { status = 'At least one Dirichlet edge is needed.'; return; }
  const mask = geomlib.mcgp2dInside(input.vertices, input.all, Array.from(pts));
  const idx = [];
  for (let p = 0; p < res * res; ++p) if (mask[p]) idx.push(p);
  pixelOf = Uint32Array.from(idx);
  interior = new Float32Array(2 * idx.length);
  idx.forEach((p, k) => { interior[2 * k] = pts[2 * p]; interior[2 * k + 1] = pts[2 * p + 1]; });
}

let chunk = 512;
function step() {
  if (!interior || interior.length === 0 || paused) return;
  const t0 = performance.now();
  while (performance.now() - t0 < FRAME_BUDGET_MS) {
    const n = interior.length / 2;
    const count = Math.min(chunk, n - cursor);
    const pts = Array.from(interior.subarray(2 * cursor, 2 * (cursor + count)));
    const t1 = performance.now();
    const r = geomlib.mcgp2dSolveMixed({
      ...input, points: pts, source, walks: WALKS_PER_PASS,
      seed: (passCount * 9973 + cursor + 1) >>> 0,
    });
    const dt = performance.now() - t1;
    if (!r.success) { status = 'Solver rejected the scene.'; interior = null; return; }
    for (let k = 0; k < count; ++k) {
      const p = pixelOf[cursor + k];
      sum[p] += r.values[k];
      err2[p] += r.stderr[k] * r.stderr[k];
      passes[p] += 1;
      mean[p] = sum[p] / passes[p];
    }
    walkTime += dt;
    totalWalks += count * WALKS_PER_PASS;
    // Keep one call near 8 ms so a frame does a few of them.
    chunk = Math.max(64, Math.min(8192, Math.round(chunk * (dt > 0 ? 8 / dt : 2))));
    cursor += count;
    if (cursor >= n) { cursor = 0; passCount += 1; }
  }
  if (gradPending && passCount >= 2) computeGradient();
}

function computeGradient() {
  gradPending = false;
  const N = 18, pts = [];
  for (let j = 0; j < N; ++j)
    for (let i = 0; i < N; ++i) pts.push(((i + 0.5) / N) * 2 - 1, 1 - ((j + 0.5) / N) * 2);
  const inside = geomlib.mcgp2dInside(input.vertices, input.all, pts);
  const q = [];
  for (let k = 0; k < N * N; ++k) if (inside[k]) q.push(pts[2 * k], pts[2 * k + 1]);
  if (!q.length) return;
  const r = geomlib.mcgp2dSolveMixed({ ...input, points: q, source, walks: 512, seed: 77, gradient: true });
  if (r.success) gradient = { pts: q, g: r.gradient };
}

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------

// Viridis, polynomial fit (perceptually uniform, colour-blind safe).
function viridis(t) {
  t = Math.min(1, Math.max(0, t));
  const c = [
    [0.2777273272234177, 0.005407344544966578, 0.3340998053353061],
    [0.1050930431085774, 1.404613529898575, 1.384590162594685],
    [-0.3308618287255563, 0.214847559468213, 0.09509516302823659],
    [-4.634230498983486, -5.799100973351585, -19.33244095627987],
    [6.228269936347081, 14.17993336680509, 56.69055260068105],
    [4.776384997670288, -13.74514537774601, -65.35303263337234],
    [-5.435455855934631, 4.645852612178535, 26.3124352495832],
  ];
  const out = [0, 0, 0];
  for (let ch = 0; ch < 3; ++ch) {
    let v = c[6][ch];
    for (let k = 5; k >= 0; --k) v = v * t + c[k][ch];
    out[ch] = Math.round(255 * Math.min(1, Math.max(0, v)));
  }
  return out;
}

(function legend() {
  const stops = [];
  for (let i = 0; i <= 10; ++i) { const [r, g, b] = viridis(i / 10); stops.push(`rgb(${r},${g},${b}) ${i * 10}%`); }
  $('legend').style.background = `linear-gradient(to right, ${stops.join(',')})`;
})();

const field = document.createElement('canvas');
const fctx = field.getContext('2d');

function fieldRange(arr) {
  let lo = Infinity, hi = -Infinity;
  for (const v of arr) if (Number.isFinite(v)) { if (v < lo) lo = v; if (v > hi) hi = v; }
  if (!(hi > lo)) { lo = Number.isFinite(lo) ? lo - 0.5 : 0; hi = lo + 1; }
  return [lo, hi];
}

function currentField() {
  if (!$('showErr').checked) return mean;
  const e = new Float32Array(res * res).fill(NaN);
  for (let p = 0; p < res * res; ++p) if (passes[p]) e[p] = Math.sqrt(err2[p]) / passes[p];
  return e;
}

function drawField(f, lo, hi) {
  field.width = res; field.height = res;
  const img = fctx.createImageData(res, res);
  for (let p = 0; p < res * res; ++p) {
    const v = f[p];
    if (!Number.isFinite(v)) { img.data[4 * p + 3] = 0; continue; }
    const [r, g, b] = viridis((v - lo) / (hi - lo));
    img.data[4 * p] = r; img.data[4 * p + 1] = g; img.data[4 * p + 2] = b; img.data[4 * p + 3] = 255;
  }
  fctx.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = true;
  ctx.drawImage(field, 0, 0, view.w, view.h);
}

// Two passes of a 3x3 box filter over interior pixels only, so isolines
// follow the converging field rather than per-pixel Monte Carlo noise. The
// colour map still shows the unfiltered estimate.
function smoothed(f) {
  let a = f;
  for (let it = 0; it < 2; ++it) {
    const b = new Float32Array(res * res).fill(NaN);
    for (let j = 0; j < res; ++j)
      for (let i = 0; i < res; ++i) {
        if (!Number.isFinite(a[j * res + i])) continue;
        let s = 0, n = 0;
        for (let dj = -1; dj <= 1; ++dj)
          for (let di = -1; di <= 1; ++di) {
            const x = i + di, y = j + dj;
            if (x < 0 || y < 0 || x >= res || y >= res) continue;
            const v = a[y * res + x];
            if (Number.isFinite(v)) { s += v; ++n; }
          }
        b[j * res + i] = s / n;
      }
    a = b;
  }
  return a;
}

// Marching squares on the pixel-centre lattice; cells touching the exterior
// are skipped.
function drawIsolines(f, lo, hi, count) {
  if (count <= 0) return;
  f = smoothed(f);
  const cs = view.w / res;
  ctx.strokeStyle = 'rgba(255,255,255,0.55)';
  ctx.lineWidth = 1;
  ctx.beginPath();
  for (let l = 1; l <= count; ++l) {
    const iso = lo + ((hi - lo) * l) / (count + 1);
    for (let j = 0; j + 1 < res; ++j)
      for (let i = 0; i + 1 < res; ++i) {
        const a = f[j * res + i], b = f[j * res + i + 1], c = f[(j + 1) * res + i + 1], d = f[(j + 1) * res + i];
        if (!(Number.isFinite(a) && Number.isFinite(b) && Number.isFinite(c) && Number.isFinite(d))) continue;
        const cx = (i + 0.5) * cs, cy = (j + 0.5) * cs;
        const pts = [];
        const edge = (v0, v1, x0, y0, x1, y1) => {
          if ((v0 < iso) !== (v1 < iso)) {
            const t = (iso - v0) / (v1 - v0);
            pts.push([x0 + t * (x1 - x0), y0 + t * (y1 - y0)]);
          }
        };
        edge(a, b, cx, cy, cx + cs, cy);
        edge(b, c, cx + cs, cy, cx + cs, cy + cs);
        edge(c, d, cx + cs, cy + cs, cx, cy + cs);
        edge(d, a, cx, cy + cs, cx, cy);
        for (let k = 0; k + 1 < pts.length; k += 2) { ctx.moveTo(pts[k][0], pts[k][1]); ctx.lineTo(pts[k + 1][0], pts[k + 1][1]); }
      }
  }
  ctx.stroke();
}

function drawGradient() {
  if (!gradient) return;
  let gmax = 0;
  for (let k = 0; k < gradient.g.length; k += 2) gmax = Math.max(gmax, Math.hypot(gradient.g[k], gradient.g[k + 1]));
  if (!(gmax > 0)) return;
  const L = view.w / 18 * 0.8;
  ctx.strokeStyle = 'rgba(255,255,255,0.9)';
  ctx.fillStyle = 'rgba(255,255,255,0.9)';
  ctx.lineWidth = 1.5;
  for (let k = 0; k < gradient.pts.length; k += 2) {
    // Arrows follow -∇u, the direction of flow from high to low.
    const gx = -gradient.g[k] / gmax, gy = -gradient.g[k + 1] / gmax;
    const [x, y] = toPx(gradient.pts[k], gradient.pts[k + 1]);
    const ex = x + gx * L, ey = y - gy * L;
    ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(ex, ey); ctx.stroke();
    const ang = Math.atan2(ey - y, ex - x), hl = 3 + 3 * Math.hypot(gx, gy);
    ctx.beginPath();
    ctx.moveTo(ex, ey);
    ctx.lineTo(ex - hl * Math.cos(ang - 0.5), ey - hl * Math.sin(ang - 0.5));
    ctx.lineTo(ex - hl * Math.cos(ang + 0.5), ey - hl * Math.sin(ang + 0.5));
    ctx.fill();
  }
}

function edgeColor(e) {
  if (e.type === 'N') return '#63b3ed';
  const [r, g, b] = viridis((e.value + 1) / 2);
  return `rgb(${r},${g},${b})`;
}

function drawBoundary() {
  for (const L of loops) {
    const n = L.pts.length;
    for (let i = 0; i < n; ++i) {
      const e = L.edges[i];
      const [x0, y0] = toPx(...L.pts[i]), [x1, y1] = toPx(...L.pts[(i + 1) % n]);
      const sel = selected && selected.loop === L && selected.edge === i;
      ctx.setLineDash(e.type === 'N' ? [6, 4] : []);
      ctx.lineWidth = sel ? 6 : 3.5;
      ctx.strokeStyle = sel ? '#f0b34a' : edgeColor(e);
      ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.stroke();
    }
  }
  ctx.setLineDash([]);
  if (drawing && drawing.length) {
    ctx.strokeStyle = '#f0b34a';
    ctx.lineWidth = 2;
    ctx.beginPath();
    drawing.forEach((p, k) => { const [x, y] = toPx(...p); k ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
    if (hover) { const [x, y] = toPx(...hover); ctx.lineTo(x, y); }
    ctx.stroke();
    ctx.fillStyle = '#f0b34a';
    for (const p of drawing) { const [x, y] = toPx(...p); ctx.fillRect(x - 3, y - 3, 6, 6); }
  }
}

function render() {
  ctx.fillStyle = '#0d0f12';
  ctx.fillRect(0, 0, view.w, view.h);
  const f = mean ? currentField() : null;
  if (f && interior && passCount + cursor > 0) {
    const [lo, hi] = fieldRange(f);
    drawField(f, lo, hi);
    if (!$('showErr').checked && passCount * WALKS_PER_PASS >= ISO_MIN_WALKS) drawIsolines(f, lo, hi, +$('isoCount').value);
    if ($('showGrad').checked) drawGradient();
    $('lo').textContent = lo.toPrecision(3);
    $('hi').textContent = hi.toPrecision(3);
  }
  drawBoundary();
  const wpp = passCount * WALKS_PER_PASS;
  const rate = walkTime > 0 ? (totalWalks / walkTime) * 1000 : 0;
  $('stats').innerHTML = status ||
    `${interior ? interior.length / 2 : 0} interior pixels<br>` +
    `${wpp} walks / pixel (pass ${passCount + 1}, ${interior && interior.length ? Math.round((100 * cursor) / (interior.length / 2)) : 0}%)<br>` +
    `${Math.round(rate).toLocaleString()} walks / s${paused ? ' — paused' : ''}` +
    (wpp < ISO_MIN_WALKS && +$('isoCount').value > 0 ? `<br>Isolines appear at ${ISO_MIN_WALKS} walks / pixel` : '');
}

function frame() {
  step();
  render();
  requestAnimationFrame(frame);
}

// ---------------------------------------------------------------------------
// Interaction
// ---------------------------------------------------------------------------

let hover = null;

function eventWorld(ev) {
  const r = canvas.getBoundingClientRect();
  return toWorld(((ev.clientX - r.left) / r.width) * view.w, ((ev.clientY - r.top) / r.height) * view.h);
}

function pickEdge(p) {
  const [px, py] = toPx(...p);
  let best = null, bestD = PICK_RADIUS_PX;
  for (const L of loops)
    for (let i = 0; i < L.pts.length; ++i) {
      const [ax, ay] = toPx(...L.pts[i]), [bx, by] = toPx(...L.pts[(i + 1) % L.pts.length]);
      const ex = bx - ax, ey = by - ay, l2 = ex * ex + ey * ey;
      const t = l2 > 0 ? Math.max(0, Math.min(1, ((px - ax) * ex + (py - ay) * ey) / l2)) : 0;
      const d = Math.hypot(ax + t * ex - px, ay + t * ey - py);
      if (d < bestD) { bestD = d; best = { loop: L, edge: i }; }
    }
  return best;
}

function closeDrawing() {
  if (drawing && drawing.length >= 3) {
    loops.push(makeLoop(drawing, () => ({ type: 'D', value: 0 })));
    selected = { loop: loops[loops.length - 1], edge: 0 };
  }
  drawing = null;
  $('drawBtn').classList.remove('active');
  syncEdgeBox();
  resetSolve();
}

canvas.addEventListener('pointermove', (ev) => { hover = eventWorld(ev); });
canvas.addEventListener('pointerdown', (ev) => {
  const p = eventWorld(ev);
  if (drawing) {
    if (drawing.length >= 3) {
      const [fx, fy] = toPx(...drawing[0]), [x, y] = toPx(...p);
      if (Math.hypot(fx - x, fy - y) < 10) { closeDrawing(); return; }
    }
    drawing.push(p);
    return;
  }
  selected = pickEdge(p);
  syncEdgeBox();
});
window.addEventListener('keydown', (ev) => {
  if (!drawing) return;
  if (ev.key === 'Enter') closeDrawing();
  if (ev.key === 'Escape') { drawing = null; $('drawBtn').classList.remove('active'); }
});

function syncEdgeBox() {
  const box = $('edgeBox');
  box.hidden = !selected;
  if (!selected) return;
  const e = selected.loop.edges[selected.edge];
  $('typeD').classList.toggle('active', e.type === 'D');
  $('typeN').classList.toggle('active', e.type === 'N');
  $('edgeValLabel').textContent = e.type === 'D' ? 'Value u' : 'Outward flux';
  $('edgeVal').value = e.value;
  $('edgeValOut').textContent = (+e.value).toFixed(2);
}

function editSelected(fn) {
  if (!selected) return;
  fn(selected.loop.edges[selected.edge]);
  syncEdgeBox();
  resetSolve();
}

$('typeD').onclick = () => editSelected((e) => { e.type = 'D'; });
$('typeN').onclick = () => editSelected((e) => { e.type = 'N'; e.value = 0; });
$('edgeVal').oninput = () => editSelected((e) => { e.value = +$('edgeVal').value; });
$('applyLoop').onclick = () => {
  if (!selected) return;
  const src = selected.loop.edges[selected.edge];
  selected.loop.edges = selected.loop.edges.map(() => ({ ...src }));
  syncEdgeBox();
  resetSolve();
};
$('drawBtn').onclick = () => {
  drawing = drawing ? null : [];
  $('drawBtn').classList.toggle('active', !!drawing);
};
$('clearBtn').onclick = () => { loops = []; selected = null; syncEdgeBox(); resetSolve(); };
document.querySelectorAll('[data-preset]').forEach((b) => {
  b.onclick = () => { loops = PRESETS[b.dataset.preset](); selected = null; syncEdgeBox(); resetSolve(); };
});
$('source').oninput = () => { source = +$('source').value; $('sourceOut').textContent = source; resetSolve(); };
$('res').onchange = () => { res = +$('res').value; resetSolve(); };
$('isoCount').oninput = () => { $('isoOut').textContent = $('isoCount').value; };
$('showGrad').onchange = () => { if ($('showGrad').checked && !gradient) gradPending = true; };
$('pauseBtn').onclick = () => { paused = !paused; $('pauseBtn').textContent = paused ? 'Resume' : 'Pause'; };

// ---------------------------------------------------------------------------
// Start
// ---------------------------------------------------------------------------

async function init() {
  const url = new URL(`${import.meta.env.BASE_URL}geomlib.js`, window.location.href);
  const { default: createGeomlibModule } = await import(/* @vite-ignore */ url.href);
  geomlib = await createGeomlibModule();
  loops = PRESETS.plate();
  resetSolve();
}

requestAnimationFrame(frame);
init().catch((e) => { status = `Failed to load WebAssembly: ${e.message}`; });
