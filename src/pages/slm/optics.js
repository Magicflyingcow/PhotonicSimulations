function fft1d(re, im, N) {
  // Bit reversal
  let j = 0;
  for (let i = 0; i < N; i++) {
    if (i < j) {
      const tr = re[i]; re[i] = re[j]; re[j] = tr;
      const ti = im[i]; im[i] = im[j]; im[j] = ti;
    }
    let m = N >> 1;
    while (m >= 1 && j >= m) { j -= m; m >>= 1; }
    j += m;
  }
  // Cooley–Tukey
  for (let s = 1; s <= Math.log2(N); s++) {
    const m = 1 << s;
    const m2 = m >> 1;
    const theta = -2 * Math.PI / m;
    const wpr = Math.cos(theta);
    const wpi = Math.sin(theta);
    for (let k = 0; k < N; k += m) {
      let wr = 1, wi = 0;
      for (let j = 0; j < m2; j++) {
        const tpr = wr * re[k + j + m2] - wi * im[k + j + m2];
        const tpi = wr * im[k + j + m2] + wi * re[k + j + m2];
        const ur = re[k + j];
        const ui = im[k + j];
        re[k + j] = ur + tpr;
        im[k + j] = ui + tpi;
        re[k + j + m2] = ur - tpr;
        im[k + j + m2] = ui - tpi;
        const tmp = wr; // w *= wp
        wr = tmp * wpr - wi * wpi;
        wi = tmp * wpi + wi * wpr;
      }
    }
  }
}

export function fft2d(re, im, n, tmpRe, tmpIm) {
  // rows
  for (let y = 0; y < n; y++) {
    const off = y * n;
    fft1d(re.subarray(off, off + n), im.subarray(off, off + n), n);
  }
  // cols (use temps)
  for (let x = 0; x < n; x++) {
    for (let y = 0; y < n; y++) {
      const off = y * n + x;
      tmpRe[y] = re[off];
      tmpIm[y] = im[off];
    }
    fft1d(tmpRe, tmpIm, n);
    for (let y = 0; y < n; y++) {
      const off = y * n + x;
      re[off] = tmpRe[y];
      im[off] = tmpIm[y];
    }
  }
}

export function ifft2d(re, im, n, tmpRe, tmpIm) {
  const total = n * n;
  for (let i = 0; i < total; i++) im[i] = -im[i]; // conjugate
  fft2d(re, im, n, tmpRe, tmpIm);
  const inv = 1 / total;
  for (let i = 0; i < total; i++) { re[i] *= inv; im[i] = -im[i] * inv; }
}

export const TWO_PI = Math.PI * 2;
export function mod2pi(value) {
  const remainder = value % TWO_PI;
  return remainder < 0 ? remainder + TWO_PI : remainder;
}

// Unit illumination, phase-only modulation and a centred Fourier plane.
// Divide by the total power of the unnormalised FFT so the bins sum to 1.
export function reconstruct(phase, size) {
  const n = size * size;
  const re = new Float32Array(n);
  const im = new Float32Array(n);
  for (let i = 0; i < n; i++) {
    re[i] = Math.cos(phase[i]);
    im[i] = Math.sin(phase[i]);
  }
  fft2d(re, im, size, new Float32Array(size), new Float32Array(size));
  const power = new Float32Array(n);
  let peak = 0;
  for (let y = 0; y < size; y++) {
    for (let x = 0; x < size; x++) {
      const k = ((y + size / 2) % size) * size + (x + size / 2) % size;
      const value = (re[k] ** 2 + im[k] ** 2) / (n * n);
      power[y * size + x] = value;
      if (value > peak) peak = power[y * size + x];
    }
  }
  return { power, peak };
}

// Rasterise a swept circular brush. Read from the mask at stroke start so
// overlapping samples add the phase once, regardless of pointer event rate.
export function paint(phase, size, stroke, end) {
  const { base, start, radius, mode, angle } = stroke;
  const dx = end.x - start.x;
  const dy = end.y - start.y;
  const lengthSquared = dx * dx + dy * dy;
  const x0 = Math.max(0, Math.min(start.x, end.x) - radius);
  const x1 = Math.min(size - 1, Math.max(start.x, end.x) + radius);
  const y0 = Math.max(0, Math.min(start.y, end.y) - radius);
  const y1 = Math.min(size - 1, Math.max(start.y, end.y) + radius);
  for (let y = y0; y <= y1; y++) {
    for (let x = x0; x <= x1; x++) {
      const u = x - start.x, v = y - start.y;
      const t = lengthSquared ? Math.max(0, Math.min(1, (u * dx + v * dy) / lengthSquared)) : 0;
      if ((u - t * dx) ** 2 + (v - t * dy) ** 2 > radius ** 2) continue;
      const i = y * size + x;
      phase[i] = mode === "erase" ? 0 : mod2pi(angle + (mode === "add" ? base[i] : 0));
    }
  }
  stroke.start = end;
}
