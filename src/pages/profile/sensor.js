// A periodic complex Gaussian field. Keep the underlying noise when changing
// grain size so both resolutions and all settings sample the same scene.
export const period = 512;

export function createNoise(random = Math.random) {
  const real = new Float32Array(period ** 2);
  const imaginary = new Float32Array(real.length);
  for (let i = 0; i < real.length; i++) {
    const radius = Math.sqrt(-2 * Math.log(Math.max(1e-12, random())));
    const phase = 2 * Math.PI * random();
    real[i] = radius * Math.cos(phase);
    imaginary[i] = radius * Math.sin(phase);
  }
  return { real, imaginary };
}

// Transpose each pass so both convolutions read contiguous rows.
// The power-of-two tile wraps at its edges.
function blurRows(source, target, kernel) {
  const radius = (kernel.length - 1) / 2;
  for (let y = 0; y < period; y++) {
    const start = y * period;
    for (let x = 0; x < period; x++) {
      let sum = 0;
      for (let k = 0; k < kernel.length; k++) {
        sum += source[start + ((x + k - radius) & (period - 1))] * kernel[k];
      }
      target[x * period + y] = sum;
    }
  }
}

export function speckle({ real, imaginary }, sigma) {
  const radius = Math.ceil(3 * sigma);
  const kernel = Float32Array.from({ length: 2 * radius + 1 },
    (_, i) => Math.exp(-0.5 * ((i - radius) / sigma) ** 2));
  const scratch = new Float32Array(real.length);
  const field = new Float32Array(real.length);
  const intensity = new Float32Array(real.length);
  for (const source of [real, imaginary]) {
    blurRows(source, scratch, kernel);
    blurRows(scratch, field, kernel);
    for (let i = 0; i < field.length; i++) intensity[i] += field[i] ** 2;
  }

  // The constant kernel gain cancels in the same peak normalization as before.
  let peak = 0;
  for (const value of intensity) peak = Math.max(peak, value);
  for (let i = 0; i < intensity.length; i++) {
    intensity[i] = (intensity[i] / (peak || 1)) ** 0.8;
  }
  return intensity;
}

export function createFrame(size) {
  return {
    pixels: new Float32Array(size * size),
    columns: new Float64Array(size),
    rows: new Float64Array(size),
  };
}

// Only the fractional part of the translation needs interpolation.
// Sum the sampled values before any colour mapping or projection scaling.
export function sampleFrame(source, frame, x, y, smooth) {
  const { pixels, columns, rows } = frame;
  const size = columns.length;
  const left = smooth ? Math.floor(x) : Math.round(x);
  const top = smooth ? Math.floor(y) : Math.round(y);
  const fx = x - left;
  const fy = y - top;
  const mask = period - 1;
  columns.fill(0);
  rows.fill(0);
  for (let j = 0; j < size; j++) {
    const a = ((top + j) & mask) * period;
    const b = ((top + j + 1) & mask) * period;
    for (let i = 0; i < size; i++) {
      const u = (left + i) & mask;
      const v = (u + 1) & mask;
      const index = j * size + i;
      pixels[index] = smooth
        ? (source[a + u] * (1 - fx) + source[a + v] * fx) * (1 - fy)
          + (source[b + u] * (1 - fx) + source[b + v] * fx) * fy
        : source[a + u];
      columns[i] += pixels[index];
      rows[j] += pixels[index];
    }
  }
}

export function displacement(phase, frequency, amplitude, size) {
  return frequency === 0 ? 0 : size * amplitude / 100 * Math.sin(phase);
}
