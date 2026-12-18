import { fftRadix2 } from "../../lib/fft.js";

export const minPixels = 128, maxPixels = 2048;
// The optical field and FFT use the finest grid, independent of the camera.
const pixels = maxPixels;
export const columns = 512;
export const widthMm = 6;
export const centre = 850;
export const defaultBandwidth = 50; // Gaussian intensity FWHM, nm
export const minNm = 770, maxNm = 930;
export const index = 1.38;
export const resolutionUm = bandwidth => 2 * Math.log(2) / Math.PI * centre ** 2 / bandwidth / index / 1000;
export const slowdown = 1000;
export const volumeSlices = 17;
export const spanMm = 4;
export const sliceMm = (slice, slices) => slices === 1 ? 0 : spanMm * (slice / (slices - 1) - .5);
export const playbackSeconds = (rate, speed, slices) => columns * slices * slowdown / (1000 * rate * speed);
const k = nm => 2 * Math.PI * 1000 / nm; // radians per µm in air
const deltaK = (k(minNm) - k(maxNm)) / pixels;
// Each reflector contributes a round-trip phase of 2 k n z.
export const depthStep = Math.PI / (index * pixels * deltaK);
export const rows = Math.round(800 / depthStep);
export const lateralMm = column => widthMm * (column / (columns - 1) - .5);
const gaussian = x => Math.exp(-x * x);

// Every line sensor spans the same wavelength interval over its active length.
export const spectralPitch = size => (maxNm - minNm) / size;
export const wavelength = (i, size) => minNm + (i + .5) * spectralPitch(size);
export const depthLimit = size => size * depthStep / 2;
const lambdaStep = spectralPitch(pixels);
function envelope(bandwidth) {
  return Float64Array.from({ length: pixels }, (_, i) =>
    gaussian(2 * Math.sqrt(Math.log(2)) * (wavelength(i, pixels) - centre) / bandwidth));
}
export const source = envelope(defaultBandwidth);
const detectorGrid = new Float64Array(pixels);
const uniformK = new Float64Array(pixels);
for (let i = 0; i < pixels; i++) {
  const nm = wavelength(i, pixels);
  detectorGrid[i] = (k(nm) - k(maxNm)) / deltaK - .5;
  uniformK[i] = (2 * Math.PI * 1000 / (k(maxNm) + (i + .5) * deltaK) - minNm) / lambdaStep - .5;
}

function sample(values, position) {
  const x = Math.max(0, Math.min(values.length - 1, position));
  const i = Math.min(values.length - 2, Math.floor(x));
  return values[i] + (values[i + 1] - values[i]) * (x - i);
}

// Deterministic scatterers let a rescan compare line rates at the same location.
function random(seed) {
  let state = (Math.imul(seed + 1, 2654435761) ^ 0x67452301) >>> 0;
  return () => {
    state ^= state << 13;
    state ^= state >>> 17;
    state ^= state << 5;
    return (state >>> 0) / 4294967296;
  };
}

const vessels = [-2.43, -1.75, -1.1, .86, 1.66, 2.29, 2.6];

// Synthetic retinal section. Depth and layer widths are illustrative, in µm.
// Random complex weights represent sub-resolution scattering phases.
export function retina(column, y = 0) {
  const x = lateralMm(column);
  // Fix speckle to tissue coordinates. The middle slice matches the 2D demo.
  const seed = column + Math.round(y * 1000) * (columns + 1);
  const rand = random(seed);
  const next = random(seed + 1);
  const re = new Float64Array(pixels);
  const im = new Float64Array(pixels);
  const radius = Math.hypot(x, y);
  const pit = gaussian(radius / .46);
  const curve = 455 + 11 * x + 6 * y - 9 * radius * radius + 4 * Math.sin(3 * x) + 1.3 * Math.sin(18 * x);
  const outer = curve - 87 - 34 * gaussian(radius / .72);
  const inner = 196 - 173 * pit + 14 * Math.sin(2 * x) + 13 * x;
  const surface = outer - inner;
  const shadow = vessels.reduce((f, v, i) => {
    const path = v + .16 * y * Math.cos(i) + .07 * Math.sin(y * (i + 1));
    return f + gaussian((x - path) / (.028 + .012 * (i % 3)));
  }, 0);
  for (let j = 0; j < rows; j++) {
    const z = j * depthStep;
    const d = z - curve;
    const layer = (z - surface) / inner;
    let weight = 0;
    if (layer >= 0 && layer < 1) {
      // Alternating high and low backscatter from the inner retinal layers.
      weight = layer < .15 ? 4.8 : layer < .32 ? 1.25 : layer < .55 ? 3.1
        : layer < .85 ? 1.1 : 3.6;
      weight *= 1 - .75 * pit;
      weight += 5 * shadow * gaussian((layer - .12) / .07);
    } else if (z >= outer && d < 12) {
      weight = .65;
    } else if (d >= 12) {
      const channels = Math.sin(d * .072 + 1.5 * Math.cos(x * 11 + y * 2)) + Math.cos(x * 32 - y * 5 + Math.sin(d * .09)) + .6 * Math.cos(x * 12 + d * .06);
      weight = (channels > .65 ? .48 : 3.1) * Math.exp(-d / 125);
    }
    weight += 6 * gaussian((z - surface) / 2.8) + 3.6 * gaussian((d + 60) / 2.3)
      + 7 * gaussian((d + 42) / 5) + 4 * gaussian((d + 16) / 3.5) + 11 * gaussian(d / 7);
    if (layer > .2) weight *= Math.exp(-1.6 * shadow);
    const amplitude = .0013 * weight;
    re[j] = amplitude * (rand() + next() - 1);
    im[j] = amplitude * (rand() + next() - 1);
  }
  return { re, im };
}

// In the weak-sample limit, retain the reference background and cross term.
// The forward FFT evaluates the sum of the depth-dependent fringes on a
// uniform k grid. Project it onto a line sensor calibrated in wavelength.
export function expose(scatterers, rate, column, spectrum = source) {
  const re = scatterers.re.slice(), im = scatterers.im.slice();
  fftRadix2(re, im);
  const raw = new Float32Array(pixels);
  const rand = random(column + columns + 1);
  for (let i = 0; i < pixels; i++) {
    const signal = spectrum[i] * (1 + 2 * sample(re, detectorGrid[i]));
    // Normalised reference shot noise grows as exposure time falls.
    const noise = (rand() + rand() + rand() - 1.5) * .018 * Math.sqrt(rate / 70 * spectrum[i]);
    raw[i] = Math.max(0, signal + noise);
  }
  return raw;
}

// Integrate over the width of each pixel, including fractional overlaps for
// non-divisors of 2048. Normalise by width to keep intensity units comparable.
export function readSensor(field, size) {
  if (size === pixels) return field;
  const raw = new Float64Array(size);
  const width = pixels / size;
  for (let i = 0; i < size; i++) {
    const left = i * width, right = Math.min(pixels, (i + 1) * width);
    for (let j = Math.floor(left); j < right; j++) {
      raw[i] += field[j] * (Math.min(j + 1, right) - Math.max(j, left));
    }
    raw[i] /= width;
  }
  return raw;
}

export function sensor(size = maxPixels, bandwidth = defaultBandwidth) {
  if (!Number.isInteger(size) || size < minPixels || size > maxPixels) {
    throw new RangeError("Sensor size must be an integer from 128 to 2048");
  }
  if (!(bandwidth >= 10 && bandwidth <= 100)) throw new RangeError("SLD bandwidth must be 10–100 nm");
  const spectrum = bandwidth === defaultBandwidth ? source : envelope(bandwidth);
  return { size, bandwidth, spectrum, reference: readSensor(spectrum, size) };
}

export function reconstruct(raw, reference = sensor(raw.length).reference) {
  const fringe = new Float64Array(raw.length);
  const re = new Float64Array(pixels), im = new Float64Array(pixels);
  for (let i = 0; i < raw.length; i++) fringe[i] = raw[i] - reference[i];
  // Resample the pixel centres to the common k grid. Interpolation cannot
  // recover frequencies above the native Nyquist limit of the camera.
  for (let i = 0; i < pixels; i++) {
    re[i] = sample(fringe, (uniformK[i] + .5) * raw.length / pixels - .5);
  }
  fftRadix2(re, im);
  const depth = new Float32Array(Math.min(rows, Math.ceil(raw.length / 2)));
  for (let i = 0; i < depth.length; i++) {
    depth[i] = 20 * Math.log10(Math.max(1e-9, Math.hypot(re[i], im[i]) / pixels));
  }
  return depth;
}

// Keep the original exposure for like-for-like comparisons at any pixel count.
function measure(field, rate, camera) {
  const raw = readSensor(field, camera.size);
  return { field, rate, raw, depth: reconstruct(raw, camera.reference) };
}

// One k-clocked laser sweep produces one A-scan. The sweep is linear in
// wavenumber, so time samples are not equally spaced in wavelength.
export const laserCentre = 1050;
export const sweepSamples = 1024;
const padded = 4096;

export function sweptSource(span = 100) {
  if (!(span >= 60 && span <= 120)) throw new RangeError("Sweep span must be 60–120 nm");
  const highK = k(laserCentre - span / 2);
  const step = (highK - k(laserCentre + span / 2)) / (sweepSamples - 1);
  const wavelengths = new Float64Array(sweepSamples);
  const power = new Float64Array(sweepSamples);
  for (let i = 0; i < sweepSamples; i++) {
    wavelengths[i] = 2 * Math.PI * 1000 / (highK - i * step);
    power[i] = gaussian(2 * Math.sqrt(Math.log(2)) * (i / (sweepSamples - 1) - .5) / .6);
  }
  // Round-trip phase advances by 2 n Δk z. Convert between the common tissue
  // grid and the FFT bins for this sweep, with zero padding for interpolation.
  const binsPerRow = depthStep * index * padded * step / Math.PI;
  return { swept: true, bandwidth: span, wavelengths, power, binsPerRow };
}

export function sweptDepth(difference, laser) {
  const re = new Float64Array(padded), im = new Float64Array(padded);
  re.set(difference);
  fftRadix2(re, im);
  const bins = new Float64Array(padded / 2);
  for (let j = 0; j < bins.length; j++) bins[j] = Math.hypot(re[j], im[j]) / difference.length;
  const depth = new Float32Array(rows);
  for (let j = 0; j < rows; j++) {
    depth[j] = 20 * Math.log10(Math.max(1e-9, sample(bins, j * laser.binsPerRow)));
  }
  return depth;
}

export function balancedSweep(scatterers, rate, seed, laser) {
  const re = new Float64Array(padded), im = new Float64Array(padded);
  re.set(scatterers.re);
  im.set(scatterers.im);
  fftRadix2(re, im);
  const a = new Float32Array(sweepSamples), b = new Float32Array(sweepSamples);
  const raw = new Float32Array(sweepSamples);
  const rand = random(seed + columns + 1);
  const noise = () => rand() + rand() + rand() - 1.5;
  for (let i = 0; i < sweepSamples; i++) {
    const bin = i * laser.binsPerRow;
    const r = sample(re, bin), q = sample(im, bin);
    const power = laser.power[i] * (1 + .04 * noise());
    // Complementary 50:50 outputs |1 ± E|² / 2 share the same laser
    // fluctuations, with independent normalised shot noise on each diode.
    const background = .5 * power * (1 + r * r + q * q);
    const shot = .009 * Math.sqrt(power * rate / 100);
    a[i] = Math.max(0, background + power * r + shot * noise());
    b[i] = Math.max(0, background - power * r + shot * noise());
    raw[i] = a[i] - b[i];
  }
  return { rate, a, b, raw, depth: sweptDepth(raw, laser) };
}

export function acquire(column, rate, camera = sensor(), y = 0) {
  const seed = column + Math.round(y * 1000) * (columns + 1);
  const tissue = retina(column, y);
  if (camera.swept) return balancedSweep(tissue, rate, seed, camera);
  return measure(expose(tissue, rate, seed, camera.spectrum), rate, camera);
}

function sampleAt(scan, i, rate) {
  const y = sliceMm(Math.floor(i / columns), scan.slices ?? 1);
  return acquire(i % columns, rate, scan.camera, y);
}

// Volumes retain reconstructed depths and exposure times. Regenerate a
// selected spectrum deterministically instead of keeping thousands of FFTs.
function storeLine(scan, line) {
  scan.lines.push(scan.slices > 1 ? { rate: line.rate, depth: line.depth } : line);
}

export function lineAt(scan, i) {
  const line = scan.lines[i];
  return line.raw ? line : sampleAt(scan, i, line.rate);
}

export function newScan(rate, camera = sensor(), slices = 1) {
  const scan = { camera, slices, lines: [], position: 1 };
  advance(scan, 0, rate);
  return scan;
}

// Reuse the original exposure when only the pixel pitch changes. Regenerate
// tissue at the same coordinates and line rate if the illumination changes.
export function reprocess(scan, target, limit) {
  for (let i = target.lines.length; i < Math.min(scan.lines.length, limit); i++) {
    const line = scan.lines[i];
    const sameSource = !target.camera.swept && target.camera.bandwidth === scan.camera.bandwidth;
    storeLine(target, sameSource && line.field
      ? measure(line.field, line.rate, target.camera)
      : sampleAt(target, i, line.rate));
  }
}

export function changeSensor(scan, size, bandwidth = scan.camera.bandwidth) {
  const camera = scan.camera.swept ? sweptSource(bandwidth) : sensor(size, bandwidth);
  const target = { ...scan, camera, lines: [] };
  reprocess(scan, target, scan.lines.length);
  return target;
}

// kHz equals lines per ms. Playback changes the clock only. The absolute
// line index carries fractional acquisition time across B-scan boundaries.
export function advance(scan, elapsedMs, rate, speed = 1) {
  const total = (scan.slices ?? 1) * columns;
  scan.position = Math.min(total, scan.position + elapsedMs * rate * speed / slowdown);
  while (scan.lines.length < Math.floor(scan.position)) {
    storeLine(scan, sampleAt(scan, scan.lines.length, rate));
  }
  return scan.lines.length;
}
