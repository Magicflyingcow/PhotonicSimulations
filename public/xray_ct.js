import { $, imageMap, cool, ink, stage, updateFields } from './medical.js';
import { acquireScan, drawScanner } from './scanner.js';

const N = 256;
const phantomCanvas = $('phantomCanvas');
const sinogramCanvas = $('sinogramCanvas');
const reconCanvas = $('reconCanvas');

const defaults = { angles: 180, detectors: 160, photons: 8000, pixelPitch: 1.0, smooth: 0.3 };

const controls = {
  angles: $('angles'),
  detectors: $('detectors'),
  photons: $('photons'),
  pixelPitch: $('pixelPitch'),
  smooth: $('smooth'),
  runScan: $('runScan'),
  rerun: $('rerun'),
  reset: $('reset'),
};

function seededRng(seed = 123456789) {
  let x = seed >>> 0;
  return () => {
    x ^= x << 13; x ^= x >>> 17; x ^= x << 5;
    return ((x >>> 0) / 4294967296);
  };
}

let rng = seededRng(7);

function poisson(lambda) {
  if (lambda <= 0) return 0;
  if (lambda < 30) {
    const L = Math.exp(-lambda);
    let k = 0;
    let p = 1;
    do {
      k++;
      p *= rng();
    } while (p > L);
    return k - 1;
  }
  const g = Math.sqrt(-2 * Math.log(Math.max(1e-12, rng()))) * Math.cos(2 * Math.PI * rng());
  return Math.max(0, Math.round(lambda + Math.sqrt(lambda) * g));
}

const ellipses = [
  { x0: 0, y0: 0, a: 0.82, b: 0.92, phi: 0, dMu: 0.020 },
  { x0: 0, y0: -0.06, a: 0.78, b: 0.86, phi: 0, dMu: -0.002 },
  { x0: -0.22, y0: 0, a: 0.15, b: 0.27, phi: -18, dMu: 0.010 },
  { x0: 0.22, y0: 0, a: 0.15, b: 0.27, phi: 18, dMu: 0.010 },
  { x0: 0, y0: 0.33, a: 0.24, b: 0.12, phi: 0, dMu: 0.016 },
  { x0: 0, y0: -0.36, a: 0.30, b: 0.10, phi: 0, dMu: -0.004 },
];

// Draw the analytic ellipses at canvas resolution, including the inner rim.
function drawSlice(ctx) {
  const fills = ['#f8f6e9', '#b6c8d8', '#819eb3', '#819eb3', '#f8f6e9', '#d7e1ea'];
  ellipses.forEach(({x0, y0, a, b, phi}, i) => {
    ctx.beginPath();
    ctx.ellipse(108 * x0, 108 * y0, 108 * a, 108 * b, phi * Math.PI / 180, 0, 2 * Math.PI);
    ctx.fillStyle = fills[i];
    ctx.fill();
    ctx.strokeStyle = ink;
    ctx.lineWidth = 1.25;
    ctx.stroke();
  });
}

function buildPhantom() {
  const mu = new Float32Array(N * N);
  const norm = (i) => (2 * i / (N - 1)) - 1;
  for (let y = 0; y < N; y++) {
    const yy = norm(y);
    for (let x = 0; x < N; x++) {
      const xx = norm(x);
      let value = 0;
      for (const e of ellipses) {
        const ph = e.phi * Math.PI / 180;
        const c = Math.cos(ph), s = Math.sin(ph);
        const xr = (xx - e.x0) * c + (yy - e.y0) * s;
        const yr = -(xx - e.x0) * s + (yy - e.y0) * c;
        if ((xr * xr) / (e.a * e.a) + (yr * yr) / (e.b * e.b) <= 1) value += e.dMu;
      }
      mu[y * N + x] = Math.max(0, value);
    }
  }
  return mu;
}

const phantom = buildPhantom();

function sampleMuBilinear(mu, x, y) {
  if (x < 0 || y < 0 || x >= N - 1 || y >= N - 1) return 0;
  const x0 = Math.floor(x), y0 = Math.floor(y);
  const dx = x - x0, dy = y - y0;
  const i00 = y0 * N + x0;
  const i10 = i00 + 1;
  const i01 = i00 + N;
  const i11 = i01 + 1;
  const v0 = mu[i00] * (1 - dx) + mu[i10] * dx;
  const v1 = mu[i01] * (1 - dx) + mu[i11] * dx;
  return v0 * (1 - dy) + v1 * dy;
}

function rampFilter(projection) {
  const n = projection.length;
  const out = new Float32Array(n);
  for (let i = 1; i < n - 1; i++) out[i] = -0.5 * projection[i - 1] + projection[i] - 0.5 * projection[i + 1];
  out[0] = out[1];
  out[n - 1] = out[n - 2];
  return out;
}

function gaussianBlur(src, sigma) {
  if (sigma <= 0.05) return src;
  const radius = Math.max(1, Math.ceil(3 * sigma));
  const k = [];
  let norm = 0;
  for (let i = -radius; i <= radius; i++) { const w = Math.exp(-(i * i) / (2 * sigma * sigma)); k.push(w); norm += w; }
  for (let i = 0; i < k.length; i++) k[i] /= norm;

  const tmp = new Float32Array(src.length);
  const out = new Float32Array(src.length);

  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      let v = 0;
      for (let j = -radius; j <= radius; j++) v += src[y * N + Math.min(N - 1, Math.max(0, x + j))] * k[j + radius];
      tmp[y * N + x] = v;
    }
  }

  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      let v = 0;
      for (let j = -radius; j <= radius; j++) v += tmp[Math.min(N - 1, Math.max(0, y + j)) * N + x] * k[j + radius];
      out[y * N + x] = v;
    }
  }
  return out;
}

function rmse(a, b) {
  let e = 0;
  for (let i = 0; i < a.length; i++) { const d = a[i] - b[i]; e += d * d; }
  return Math.sqrt(e / a.length);
}

function simulateSinogramAngle(mu, cfg, theta) {
  const { detectors, I0, pitchMm } = cfg;
  const row = new Float32Array(detectors);
  const raySteps = Math.floor(N * 1.35);
  const center = (N - 1) / 2;
  const detStepPx = N / detectors;
  const dsMm = (N * 1.45 * pitchMm) / raySteps;
  const nx = Math.cos(theta), ny = Math.sin(theta);
  const tx = -ny, ty = nx;

  for (let d = 0; d < detectors; d++) {
    const s = (d - (detectors - 1) / 2) * detStepPx;
    const x0 = center + s * nx - tx * (N * 0.75);
    const y0 = center + s * ny - ty * (N * 0.75);
    let lineIntegral = 0;
    for (let k = 0; k < raySteps; k++) {
      const t = k / (raySteps - 1);
      const x = x0 + tx * t * (N * 1.5);
      const y = y0 + ty * t * (N * 1.5);
      lineIntegral += sampleMuBilinear(mu, x, y) * dsMm;
    }
    const Imean = I0 * Math.exp(-lineIntegral);
    const measured = poisson(Imean);
    row[d] = Math.max(0, -Math.log(Math.max(1, measured) / I0));
  }
  return row;
}

imageMap(phantomCanvas, phantom, N, N, cool, .04);
const referenceMean = phantom.reduce((a, b) => a + b, 0) / phantom.length;
const view = {drawSlice, angle: 0, progress: 0};
const paint = stage($('scanner'), (ctx, width) => drawScanner(ctx, width, view));
let seed = 7;

const scan = acquireScan({
  button: controls.runScan, size: N, center: (N-1)/2, span: N, sino: sinogramCanvas,
  configure() {
    rng = seededRng(seed);
    const views = Number(controls.angles.value);
    const I0 = Number(controls.photons.value);
    view.channels = Number(controls.detectors.value);
    $('dose').textContent = (views * I0).toLocaleString();
    return {views, bins: view.channels, detectors: view.channels, I0, pitchMm: Number(controls.pixelPitch.value)};
  },
  project: (angle, config) => simulateSinogramAngle(phantom, config, angle),
  filter: rampFilter,
  display(sum, config, acquired) {
    const scale = Math.PI / config.views;
    const positive = sum.map(v => Math.max(0, v * scale));
    const recon = gaussianBlur(positive, Number(controls.smooth.value));
    imageMap(reconCanvas, recon, N, N, cool, .04);
    const error = rmse(phantom, recon);
    $('rmse').textContent = acquired ? error.toFixed(4) : '—';
    $('nrmse').textContent = acquired ? (100 * error / referenceMean).toFixed(1) + '%' : '—';
  },
  draw(angle, progress) {
    Object.assign(view, {angle, progress});
    paint();
  }
});

document.querySelector('.settings').oninput = ({target}) => {
  if (target === controls.smooth) scan.refresh();
  else scan.reset();
};
controls.rerun.onclick = () => {
  seed = (Date.now() >>> 0) || 1;
  scan.reset(true);
};
controls.reset.onclick = () => {
  for (const [key, value] of Object.entries(defaults)) controls[key].value = value;
  updateFields();
  seed = 7;
  scan.reset(false, true);
};
