import { $, clay, ink, paper, teal, cool, disk, imageMap, line, playback, reduced, stage } from './medical.js';
import { lineCoordinates } from './projection.js';

const C_CM_PER_NS = 29.9792458;
const RING_RADIUS_CM = 40;
const FOV_RADIUS_CM = 38;
const N = 128;
const N_THETA = 180;
const N_S = 128;
const LOR_HISTORY = 18;
const LIVE_TRACK_LIMIT = 140;
const LIVE_FLASH_LIMIT = 100;

const ringCanvas = $("ringCanvas");
const reconCanvas = $("reconCanvas");
const truthCanvas = $("truthCanvas");
const sinoCanvas = $("sinoCanvas");

const controls = {
  sx: $("sx"), sy: $("sy"), sigma: $("sigma"),
  source2enabled: $("source2enabled"), s2x: $("s2x"), s2y: $("s2y"), s2w: $("s2w"),
  detectors: $("detectors"),
  window: $("window"), jitter: $("jitter"),
  randomFrac: $("randomFrac"), batch: $("batch"),
  liveMode: $("liveMode"), liveRate: $("liveRate"), tofRecon: $("tofRecon"),
  run: $("run"), play: $("play"), reset: $("reset")
};

const source2Controls = $("source2controls");

const state = {
  running: false,
  detectors: 96,
  batchSize: 800,
  timingWindowNs: 1.6,
  jitterNs: 0.25,
  randomFrac: 0.15,
  liveMode: true,
  liveRate: 5,
  reconUseTOF: false,
  source1: { x: 0, y: 0, sigma: 4.0, weight: 1.0 },
  source2: { enabled: false, x: 12, y: -8, weight: 0.7 },

  trueGenerated: 0,
  trueAccepted: 0,
  trueRejected: 0,
  randAccepted: 0,
  randRejected: 0,
};

let detectorPos = [];
const recon = new Float32Array(N * N);
const truth = new Float32Array(N * N);
const sino = new Float32Array(N_THETA * N_S);
let recentLORs = [];
let liveTracks = [];
let liveFlashes = [];

function clamp(v, lo, hi) { return Math.max(lo, Math.min(hi, v)); }

function randn() {
  let u = 0, v = 0;
  while (u === 0) u = Math.random();
  while (v === 0) v = Math.random();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}

function cmToGrid(x, y, w = N, h = N) {
  const ix = Math.floor((x + FOV_RADIUS_CM) / (2 * FOV_RADIUS_CM) * w);
  const iy = Math.floor((y + FOV_RADIUS_CM) / (2 * FOV_RADIUS_CM) * h);
  return { ix, iy };
}

function index2D(x, y, width) {
  return y * width + x;
}

function buildDetectors() {
  detectorPos = [];
  const n = state.detectors;
  for (let i = 0; i < n; i++) {
    const a = (2 * Math.PI * i / n) - Math.PI;
    detectorPos.push({ x: RING_RADIUS_CM * Math.cos(a), y: RING_RADIUS_CM * Math.sin(a) });
  }
}

function nearestDetector(x, y) {
  const ang = Math.atan2(y, x);
  let idx = Math.round((ang + Math.PI) / (2 * Math.PI) * state.detectors) % state.detectors;
  if (idx < 0) idx += state.detectors;
  return idx;
}

function sampleSourcePoint() {
  const s1 = state.source1;
  const use2 = state.source2.enabled;
  let sx = s1.x, sy = s1.y;
  if (use2) {
    const total = s1.weight + state.source2.weight;
    if (Math.random() > s1.weight / total) {
      sx = state.source2.x;
      sy = state.source2.y;
    }
  }
  const sigma = s1.sigma;
  for (let tries = 0; tries < 40; tries++) {
    const x = sx + randn() * sigma;
    const y = sy + randn() * sigma;
    if (x * x + y * y < (FOV_RADIUS_CM - 0.5) ** 2) return { x, y };
  }
  return {
    x: clamp(sx, -FOV_RADIUS_CM + 0.5, FOV_RADIUS_CM - 0.5),
    y: clamp(sy, -FOV_RADIUS_CM + 0.5, FOV_RADIUS_CM - 0.5)
  };
}

function addSinogramLOR(d1, d2, weight = 1) {
  const { angle: phi, offset: s } = lineCoordinates(d1, d2);

  const ib = clamp(Math.floor(phi / Math.PI * N_THETA), 0, N_THETA - 1);
  const jb = clamp(Math.floor((s + RING_RADIUS_CM) / (2 * RING_RADIUS_CM) * N_S), 0, N_S - 1);

  sino[index2D(jb, ib, N_S)] += weight;
}

function backprojectLine(d1, d2, weight = 1) {
  const dx = d2.x - d1.x;
  const dy = d2.y - d1.y;
  const length = Math.hypot(dx, dy);
  const steps = Math.max(12, Math.ceil(length / 0.35));

  for (let k = 0; k <= steps; k++) {
    const t = k / steps;
    const x = d1.x + t * dx;
    const y = d1.y + t * dy;

    if ((x * x + y * y) > FOV_RADIUS_CM * FOV_RADIUS_CM) continue;

    const { ix, iy } = cmToGrid(x, y, N, N);
    if (ix >= 0 && ix < N && iy >= 0 && iy < N) {
      recon[index2D(ix, iy, N)] += weight;
    }
  }
}

const xWeights = new Float64Array(N);
function depositGaussian(x0, y0, sigmaCm, weight = 1) {
  const radius = 3 * sigmaCm;
  const xMin = x0 - radius, xMax = x0 + radius;
  const yMin = y0 - radius, yMax = y0 + radius;

  const gx0 = Math.max(0, Math.floor((xMin + FOV_RADIUS_CM) / (2 * FOV_RADIUS_CM) * N));
  const gx1 = Math.min(N - 1, Math.floor((xMax + FOV_RADIUS_CM) / (2 * FOV_RADIUS_CM) * N));
  const gy0 = Math.max(0, Math.floor((yMin + FOV_RADIUS_CM) / (2 * FOV_RADIUS_CM) * N));
  const gy1 = Math.min(N - 1, Math.floor((yMax + FOV_RADIUS_CM) / (2 * FOV_RADIUS_CM) * N));

  // Factor the Gaussian along each axis to keep large TOF batches responsive.
  const s2 = 2 * sigmaCm * sigmaCm;
  for (let ix = gx0; ix <= gx1; ix++) {
    const dx = ((ix + .5) / N) * 2 * FOV_RADIUS_CM - FOV_RADIUS_CM - x0;
    xWeights[ix] = Math.exp(-dx * dx / s2);
  }
  for (let iy = gy0; iy <= gy1; iy++) {
    const y = ((iy + 0.5) / N) * 2 * FOV_RADIUS_CM - FOV_RADIUS_CM;
    const yWeight = weight * Math.exp(-((y - y0) ** 2) / s2);
    for (let ix = gx0; ix <= gx1; ix++) {
      const x = ((ix + 0.5) / N) * 2 * FOV_RADIUS_CM - FOV_RADIUS_CM;
      if (x * x + y * y > FOV_RADIUS_CM * FOV_RADIUS_CM) continue;
      recon[index2D(ix, iy, N)] += yWeight * xWeights[ix];
    }
  }
}

function backprojectTOF(d1, d2, dtNs, weight = 1) {
  const dx = d2.x - d1.x;
  const dy = d2.y - d1.y;
  const L = Math.hypot(dx, dy);
  if (L < 1e-9) return;

  const ux = dx / L, uy = dy / L;
  const mx = 0.5 * (d1.x + d2.x);
  const my = 0.5 * (d1.y + d2.y);

  const offsetCm = 0.5 * C_CM_PER_NS * dtNs;
  const xTof = mx + offsetCm * ux;
  const yTof = my + offsetCm * uy;

  const sigmaTofCm = Math.max(0.7, 0.5 * C_CM_PER_NS * state.jitterNs);
  depositGaussian(xTof, yTof, sigmaTofCm, weight);
}

function addCoincidence(i, j, isTrue, dtNs = 0) {
  const d1 = detectorPos[i];
  const d2 = detectorPos[j];

  recentLORs.push({ d1, d2, isTrue });
  if (recentLORs.length > LOR_HISTORY) recentLORs.shift();

  if (state.reconUseTOF) {
    backprojectTOF(d1, d2, dtNs, 1.0);
  } else {
    backprojectLine(d1, d2, 1.0);
  }
  addSinogramLOR(d1, d2, 1.0);
}

function pushLiveTrack(evt) {
  if (!evt || !evt.p || !evt.qA || !evt.qB) return;
  liveTracks.push({
    p: evt.p,
    q1: evt.qA,
    q2: evt.qB,
    accepted: !!evt.accepted,
    age: 0,
    t: 0,
    speed: 2.7,
    ttl: 1.2
  });
  if (liveTracks.length > LIVE_TRACK_LIMIT) liveTracks.shift();
}

function pushRandomFlash(d1, d2) {
  liveFlashes.push({ d1, d2, age: 0, ttl: 0.22 });
  if (liveFlashes.length > LIVE_FLASH_LIMIT) liveFlashes.shift();
}

function updateLiveVisuals(dtSec) {
  for (let i = liveTracks.length - 1; i >= 0; i--) {
    const tr = liveTracks[i];
    tr.age += dtSec;
    tr.t = Math.min(1, tr.t + tr.speed * dtSec);
    if (tr.age >= tr.ttl) liveTracks.splice(i, 1);
  }
  for (let i = liveFlashes.length - 1; i >= 0; i--) {
    const fl = liveFlashes[i];
    fl.age += dtSec;
    if (fl.age >= fl.ttl) liveFlashes.splice(i, 1);
  }
}

function simulateTrueEventDetailed() {
  state.trueGenerated += 1;

  const p = sampleSourcePoint();
  const theta = Math.random() * Math.PI;
  const ux = Math.cos(theta), uy = Math.sin(theta);

  const pu = p.x * ux + p.y * uy;
  const pp = p.x * p.x + p.y * p.y;
  const disc = pu * pu + (RING_RADIUS_CM * RING_RADIUS_CM - pp);
  if (disc <= 0) {
    state.trueRejected += 1;
    return null;
  }

  const s = Math.sqrt(disc);
  const tA = -pu + s;
  const tB = -pu - s;

  const qA = { x: p.x + tA * ux, y: p.y + tA * uy };
  const qB = { x: p.x + tB * ux, y: p.y + tB * uy };

  const i = nearestDetector(qA.x, qA.y);
  const j = nearestDetector(qB.x, qB.y);

  const evt = { p, qA, qB, i, j, accepted: false };

  if (i === j) {
    state.trueRejected += 1;
    return evt;
  }

  const d1 = detectorPos[i];
  const d2 = detectorPos[j];
  const l1 = Math.hypot(p.x - d1.x, p.y - d1.y);
  const l2 = Math.hypot(p.x - d2.x, p.y - d2.y);

  const dt = (l1 - l2) / C_CM_PER_NS + randn() * Math.SQRT2 * state.jitterNs;
  evt.dt = dt;

  if (Math.abs(dt) <= state.timingWindowNs) {
    evt.accepted = true;
    state.trueAccepted += 1;
    addCoincidence(i, j, true, dt);
  } else {
    state.trueRejected += 1;
  }

  return evt;
}

function simulateTrueEvent() {
  simulateTrueEventDetailed();
}

function simulateRandomSingle() {
  const i = Math.floor(Math.random() * state.detectors);
  let j = Math.floor(Math.random() * state.detectors);
  if (j === i) j = (j + Math.floor(state.detectors / 2)) % state.detectors;

  const dt = (Math.random() * 2 - 1) * 8 + randn() * Math.SQRT2 * state.jitterNs;
  if (Math.abs(dt) <= state.timingWindowNs) {
    state.randAccepted += 1;
    addCoincidence(i, j, false, dt);
    pushRandomFlash(detectorPos[i], detectorPos[j]);
    return true;
  } else {
    state.randRejected += 1;
    return false;
  }
}

function simulateRandomAccidentals(nTrue) {
  const nRand = Math.max(0, Math.round(nTrue * state.randomFrac * (0.75 + 0.5 * Math.random())));
  for (let k = 0; k < nRand; k++) simulateRandomSingle();
}

function simulateBatch() {
  const n = state.batchSize;
  for (let k = 0; k < n; k++) simulateTrueEvent();
  simulateRandomAccidentals(n);
}

function simulateLiveEvent() {
  const evt = simulateTrueEventDetailed();
  pushLiveTrack(evt);

  if (Math.random() < state.randomFrac) simulateRandomSingle();
}

function clearAllData() {
  recon.fill(0);
  sino.fill(0);
  recentLORs = [];
  liveTracks = [];
  liveFlashes = [];

  state.trueGenerated = 0;
  state.trueAccepted = 0;
  state.trueRejected = 0;
  state.randAccepted = 0;
  state.randRejected = 0;
}

function gaussian2D(x, y, cx, cy, sigma, weight) {
  const dx = x - cx, dy = y - cy;
  return weight * Math.exp(-(dx * dx + dy * dy) / (2 * sigma * sigma));
}

function rebuildTruth() {
  const sigma = state.source1.sigma;
  for (let iy = 0; iy < N; iy++) {
    const y = ((iy + 0.5) / N) * 2 * FOV_RADIUS_CM - FOV_RADIUS_CM;
    for (let ix = 0; ix < N; ix++) {
      const x = ((ix + 0.5) / N) * 2 * FOV_RADIUS_CM - FOV_RADIUS_CM;
      let val = 0;
      if ((x * x + y * y) <= FOV_RADIUS_CM * FOV_RADIUS_CM) {
        val += gaussian2D(x, y, state.source1.x, state.source1.y, sigma, state.source1.weight);
        if (state.source2.enabled) {
          val += gaussian2D(x, y, state.source2.x, state.source2.y, sigma, state.source2.weight);
        }
      }
      truth[index2D(ix, iy, N)] = val;
    }
  }
}

function applyControls() {
  state.source1.x = Number(controls.sx.value);
  state.source1.y = Number(controls.sy.value);
  state.source1.sigma = Number(controls.sigma.value);
  state.source2.enabled = controls.source2enabled.checked;
  state.source2.x = Number(controls.s2x.value);
  state.source2.y = Number(controls.s2y.value);
  state.source2.weight = Number(controls.s2w.value);

  state.detectors = Number(controls.detectors.value);
  state.timingWindowNs = Number(controls.window.value);
  state.jitterNs = Number(controls.jitter.value);
  state.randomFrac = Number(controls.randomFrac.value);
  state.batchSize = Number(controls.batch.value);
  state.liveMode = controls.liveMode.checked;
  state.liveRate = Number(controls.liveRate.value);
  state.reconUseTOF = controls.tofRecon.checked;

  source2Controls.hidden = !state.source2.enabled;
  controls.liveRate.disabled = !state.liveMode;
  controls.batch.disabled = state.liveMode;
}

const radius = 124;
const px = radius / RING_RADIUS_CM;

function drawSource(ctx, source) {
  const x = source.x * px, y = source.y * px;
  const r = state.source1.sigma * px;
  const glow = ctx.createRadialGradient(x, y, 0, x, y, 3 * r);
  glow.addColorStop(0, '#f3a23b');
  glow.addColorStop(.55, '#f7b44b66');
  glow.addColorStop(1, '#ffcf8000');
  disk(ctx, x, y, r * 3, glow);
  disk(ctx, x, y, r, null, '#a4462e99');
  disk(ctx, x, y, 4.5, clay, paper, 1.5);
}

// The anatomical outline is a schematic reference. Only the chosen sources
// contribute activity to the simulated events and the maps below.
const outline = new Path2D('M0-41C37-41 45 18 23 33Q14 42 0 42');
const lobe = new Path2D('M2-27Q0-39 11-34Q20-34 20-25Q28-24 26-14Q35-8 30 3Q35 12 25 21Q23 32 14 33Q5 39 2 31Z');
const folds = new Path2D('M19-27q-9 0-8 9t-8 6M27-14q-13-1-10 8M30 4q-12 4-15-4T3 3M25 21q-2-14-11-9T4 9M14 33q-9-12 2-13');

function drawRing(ctx, width) {
  ctx.save();
  ctx.setLineDash([4, 5]);
  line(ctx, -width / 2, 0, width / 2, 0, '#314c6355');
  line(ctx, 0, -190, 0, 190, '#314c6355');
  ctx.restore();
  disk(ctx, 0, 0, 154, ink);
  disk(ctx, 0, 0, radius, '#e8eff3');
  disk(ctx, 0, 0, radius * FOV_RADIUS_CM / RING_RADIUS_CM, '#f6f6ef', '#8ca2b1');
  ctx.save();
  ctx.scale(2.38, 2.38);
  ctx.rotate(-.18);
  ctx.lineWidth = .62;
  ctx.strokeStyle = '#728799';
  ctx.fillStyle = '#b6c8d8';
  for (let side = 0; side < 2; side++) {
    ctx.scale(-1, 1);
    ctx.stroke(outline);
    ctx.fill(lobe);
    ctx.stroke(lobe);
    ctx.stroke(folds);
  }
  ctx.restore();

  const hits = new Map();
  ctx.save();
  ctx.beginPath();
  ctx.arc(0, 0, radius, 0, 2 * Math.PI);
  ctx.clip();
  for (const {d1, d2, isTrue} of recentLORs) {
    const color = isTrue ? clay : teal;
    const strong = !state.liveMode || !liveTracks.length;
    line(ctx, d1.x * px, d1.y * px, d2.x * px, d2.y * px, color + (strong ? '70' : '24'), 1.1);
  }
  for (const track of liveTracks.slice(-11)) {
    const { p, q1, q2, t, age, ttl, accepted } = track;
    const color = accepted ? clay : '#77808c';
    ctx.globalAlpha = Math.min(1, (ttl - age) * 1.6);
    for (const q of [q1, q2]) {
      const x = (p.x + (q.x - p.x) * t) * px;
      const y = (p.y + (q.y - p.y) * t) * px;
      line(ctx, p.x * px, p.y * px, x, y, color, 1.9);
      if (t < 1) disk(ctx, x, y, 4.4, color, paper, 1.4);
      else if (accepted && age < .85) hits.set(nearestDetector(q.x, q.y), clay);
    }
  }
  ctx.globalAlpha = 1;
  for (const {d1,d2} of liveFlashes.slice(-5)) {
    line(ctx, d1.x * px, d1.y * px, d2.x * px, d2.y * px, teal, 2);
    hits.set(nearestDetector(d1.x, d1.y), teal);
    hits.set(nearestDetector(d2.x, d2.y), teal);
  }
  drawSource(ctx, state.source1);
  if (state.source2.enabled) drawSource(ctx, state.source2);
  ctx.restore();

  ctx.save();
  const angle = Math.PI * 2 / state.detectors;
  ctx.rotate(-Math.PI);
  for (let i = 0; i < state.detectors; i++) {
    ctx.beginPath();
    ctx.arc(0, 0, 152.5, -angle / 2 + .004, angle / 2 - .004);
    ctx.arc(0, 0, radius + 1, angle / 2 - .004, -angle / 2 + .004, true);
    ctx.fillStyle = hits.get(i) || paper;
    ctx.fill();
    ctx.fillStyle = hits.has(i) ? '#ffd18c' : '#809bb4';
    ctx.fillRect(132, -angle * 40, 16, angle * 80);
    ctx.rotate(angle);
  }
  ctx.restore();

  if (width > 580) {
    ctx.font = '600 13px system-ui';
    ctx.fillStyle = ink;
    line(ctx, -114, -94, -154, -124, ink);
    line(ctx, -154, -124, -262, -124, ink);
    disk(ctx, -114, -94, 3, ink);
    ctx.fillText('Detector ring', -261, -132);
    const x = width / 2 - 85;
    line(ctx, x, 161, x + px * 20, 161, ink, 1.4);
    for (let i = 0; i <= 4; i++) line(ctx, x + i * px * 5, 161, x + i * px * 5, 155, ink);
    ctx.fillText('20 cm', x + 11, 148);
  }
}

const draw = stage(ringCanvas, drawRing);

function updateResults() {
  imageMap(reconCanvas, recon, N, N);
  imageMap(sinoCanvas, sino, N_S, N_THETA, cool);
  const prompt = state.trueAccepted + state.randAccepted;
  const pct = (n, total) => total ? (100 * n / total).toFixed(1) + '%' : '—';
  $('prompts').textContent = prompt.toLocaleString();
  $('efficiency').textContent = pct(state.trueAccepted, state.trueGenerated);
  $('contamination').textContent = pct(state.randAccepted, prompt);
  const ratio = state.randAccepted ? (state.trueAccepted / state.randAccepted).toFixed(2) : '—';
  $('counts').textContent = `Generated ${state.trueGenerated.toLocaleString()} true events. Accepted ${state.trueAccepted} true and ${state.randAccepted} random. Rejected ${state.trueRejected} true and ${state.randRejected} random. True/random ratio ${ratio}.`;
}

let lastTime, frame, pending = 0;
function tick(now) {
  const dt = Math.min(.1, (now - lastTime) / 1000);
  lastTime = now;
  pending += dt * (state.liveMode ? state.liveRate : 5);
  updateLiveVisuals(dt);
  if (pending >= 1) {
    while (pending >= 1) {
      if (state.liveMode) simulateLiveEvent();
      else simulateBatch();
      pending--;
    }
    updateResults();
  }
  draw();
  frame = requestAnimationFrame(tick);
}

function run(running) {
  cancelAnimationFrame(frame);
  state.running = running;
  playback(controls.play, running, 'Play', 'Paused');
  lastTime = performance.now();
  if (running) frame = requestAnimationFrame(tick);
}

function refresh(clear) {
  applyControls();
  if (clear) {
    pending = 0;
    clearAllData();
    buildDetectors();
    rebuildTruth();
    imageMap(truthCanvas, truth, N, N);
  }
  controls.run.textContent = state.liveMode ? 'Burst' : 'Batch';
  $('readout').textContent = state.detectors + ' detectors';
  updateResults();
  draw();
}

document.querySelector('.settings').oninput = ({target}) => {
  if (target === controls.liveMode) run(false);
  refresh(![controls.batch, controls.liveRate, controls.liveMode].includes(target));
};
controls.play.onclick = () => run(!state.running);
controls.reset.onclick = () => {
  run(false);
  refresh(true);
};
function burst() {
  if (state.liveMode) {
    for (let i = 0; i < state.liveRate; i++) simulateLiveEvent();
    updateLiveVisuals(.42);
  } else simulateBatch();
  updateResults();
  draw();
}
controls.run.onclick = burst;

refresh(true);
simulateBatch();
burst();
run(!reduced);
