const nmToWavenumber = (nm) => 1e7 / nm; // [cm^-1]
const wavenumberToNm = (v) => 1e7 / v;   // [nm]

// Spectrometer band (InGaAs) and broader source emission range
const SENSOR_MIN_NM = 1100;
const SENSOR_MAX_NM = 2500;
const SOURCE_MIN_NM = 400;
const SOURCE_MAX_NM = 5000;
const SOURCE_STEP_NM = 2;

// Metrology laser
const VCSEL_NM = 1532.8;
const VCSEL_WNUM = nmToWavenumber(VCSEL_NM);

// Physical constants for Planck curve (relative units)
const C2_NM_K = 1.438777e7; // second radiation constant in nm*K
const BLACKBODY_REF_NM = SENSOR_MIN_NM; // keep relative scaling anchored in-band

// Hann window for apodization
function hann(N) {
  const w = new Float64Array(N);
  for (let n = 0; n < N; n++) w[n] = 0.5 * (1 - Math.cos((2 * Math.PI * n) / (N - 1)));
  return w;
}

// Map PD raw value (~0..2) to opacity [0.15..1]
function mapPdToAlpha(pdRaw) {
  const a = pdRaw / 2;
  return Math.max(0.15, Math.min(1, a));
}

// Relative blackbody radiance (normalize to value near the detector band to keep numbers tame)
function blackbodyRel(nm, tempK = 6000) {
  const BB = (lam_nm) => {
    const lam = Math.max(1e-9, lam_nm);
    const x = C2_NM_K / (lam * tempK);
    const denom = Math.expm1(x); // e^x - 1
    return (1 / Math.pow(lam, 5)) * (1 / denom);
  };
  const ref = BB(BLACKBODY_REF_NM);
  return BB(nm) / (ref || 1);
}

// Simple radix-2 Cooley–Tukey FFT (complex in-place)
function fftRadix2(re, im) {
  const n = re.length;
  if (n === 0) return;
  if ((n & (n - 1)) !== 0) throw new Error("FFT size must be power of two");
  // Bit-reversal
  let j = 0;
  for (let i = 0; i < n; i++) {
    if (i < j) {
      [re[i], re[j]] = [re[j], re[i]];
      [im[i], im[j]] = [im[j], im[i]];
    }
    let m = n >> 1;
    while (m >= 1 && j >= m) {
      j -= m;
      m >>= 1;
    }
    j += m;
  }
  // Danielson–Lanczos
  for (let size = 2; size <= n; size <<= 1) {
    const half = size >> 1;
    const theta = (-2 * Math.PI) / size;
    const wpr = Math.cos(theta);
    const wpi = Math.sin(theta);
    for (let start = 0; start < n; start += size) {
      let wr = 1, wi = 0;
      for (let k = 0; k < half; k++) {
        const i0 = start + k;
        const i1 = i0 + half;
        const tr = wr * re[i1] - wi * im[i1];
        const ti = wr * im[i1] + wi * re[i1];
        re[i1] = re[i0] - tr;
        im[i1] = im[i0] - ti;
        re[i0] += tr;
        im[i0] += ti;
        // w *= wstep
        const wtemp = wr;
        wr = wr * wpr - wi * wpi;
        wi = wtemp * wpi + wi * wpr;
      }
    }
  }
}

// Zero-fill to next power of two times factor
function zeroFill(arr, factor = 1) {
  const N = arr.length;
  let target = 1;
  while (target < N * factor) target <<= 1;
  const out = new Float64Array(target);
  out.set(arr);
  return out;
}

// Build a mixed source: Halogen + Laser + Xenon arc
const ABSORPTION_PROFILES = {
  water: [
    { center: 1450, sigma: 25, depth: 0.35 },
    { center: 1930, sigma: 30, depth: 0.45 },
  ],
  co2: [
    { center: 2010, sigma: 18, depth: 0.3 },
    { center: 2340, sigma: 25, depth: 0.4 },
  ],
  methane: [
    { center: 1660, sigma: 20, depth: 0.32 },
    { center: 2190, sigma: 28, depth: 0.28 },
  ],
  polyethylene: [
    { center: 1720, sigma: 22, depth: 0.4 },
    { center: 2300, sigma: 26, depth: 0.25 },
  ],
  isopropyl: [
    { center: 1725, sigma: 18, depth: 0.36 },
    { center: 2305, sigma: 24, depth: 0.3 },
  ],
};

const ABSORPTION_MEDIA = [
  { id: "water", label: "Water vapor", description: "Bands near 1450 / 1930 nm" },
  { id: "co2", label: "Carbon dioxide", description: "Strong overtone pair near 2 µm" },
  { id: "methane", label: "Methane", description: "Combination bands near 1.66 / 2.2 µm" },
  { id: "polyethylene", label: "Polyethylene film", description: "Plastic absorption near 1.72 µm" },
  { id: "isopropyl", label: "Isopropyl alcohol", description: "OH bands near 1.73 / 2.3 µm" },
];

function buildSourceMix({
  halogenMag, halogenTempK = 3200,
  laserMag, laserNm, laserWidth, absorptionMedia,
  xenonMag, xenonRipplePct, xenonPeriodNm,
}) {
  const features = (absorptionMedia || []).flatMap(id => ABSORPTION_PROFILES[id] || []);
  const lambda = [];
  const B = [];
  const step = SOURCE_STEP_NM; // nm
  const lw = Math.max(0.5, laserWidth || 2);
  for (let nm = SOURCE_MIN_NM; nm <= SOURCE_MAX_NM; nm += step) {
    lambda.push(nm);
    let val = 0;
    // Halogen continuum
    if (halogenMag > 0) {
      const bb = blackbodyRel(nm, Math.max(1500, Math.min(5000, halogenTempK || 3200)));
      val += halogenMag * bb;
    }
    // Narrow laser (Gaussian)
    if (laserMag > 0) val += laserMag * Math.exp(-0.5 * ((nm - laserNm) / lw) ** 2);

    // Xenon arc: hot continuum (approx. 6000 K blackbody tail) + small spectral ripple
    if (xenonMag > 0) {
      const bb = blackbodyRel(nm, 6000); // normalized relative to BLACKBODY_REF_NM
      const ripple = 1 + (xenonRipplePct || 0) * Math.sin((2 * Math.PI * (nm - SENSOR_MIN_NM)) / Math.max(5, xenonPeriodNm || 20));
      val += xenonMag * bb * ripple;
    }

    // Optional absorption bands applied multiplicatively
    if (features.length) {
      for (const { center, sigma, depth } of features) {
        val *= 1 - depth * Math.exp(-0.5 * ((nm - center) / sigma) ** 2);
      }
    }

    B.push(val);
  }
  return { lambda, B, step };
}

function bandlimitSource(source, minNm, maxNm) {
  const { lambda, B, step } = source || {};
  const filteredLambda = [];
  const filteredB = [];
  if (!lambda || !B) return { lambda: [], B: [], step };
  for (let i = 0; i < lambda.length; i++) {
    const nm = lambda[i];
    if (nm >= minNm && nm <= maxNm) {
      filteredLambda.push(nm);
      filteredB.push(B[i]);
    }
  }
  return { lambda: filteredLambda, B: filteredB, step };
}

// Compute interferogram I(x) for OPD array x (in cm) given B(λ)
function computeInterferogram(opd_cm, source) {
  const { lambda, B } = source;
  const I = new Float64Array(opd_cm.length);
  // Normalize spectrum area
  const s = B.reduce((a, b) => a + b, 0);
  const norm = s > 0 ? 1 / s : 1;
  for (let k = 0; k < opd_cm.length; k++) {
    const x = opd_cm[k];
    let sum = 0;
    for (let i = 0; i < lambda.length; i++) {
      const v = nmToWavenumber(lambda[i]); // cm^-1
      sum += B[i] * (1 + Math.cos(2 * Math.PI * v * x));
    }
    I[k] = norm * sum;
  }
  return I;
}

// Convert interferogram sampled uniformly in OPD to spectrum via FFT-like cosine transform
function interferogramToSpectrum(I, dx_cm, { apodize, zeroFillFactor }) {
  let data = Float64Array.from(I);
  const N0 = data.length;
  // Apodization
  if (apodize) {
    const w = hann(N0);
    for (let i = 0; i < N0; i++) data[i] *= w[i];
  }
  // Zero fill (interpolation in spectral domain)
  data = zeroFill(data, zeroFillFactor);
  const N = data.length;
  // Real-to-complex FFT: pack into complex arrays
  const re = new Float64Array(N);
  const im = new Float64Array(N);
  re.set(data);
  // Execute FFT
  fftRadix2(re, im);
  // Magnitude spectrum (only positive frequencies)
  const half = N / 2;
  const mag = new Float64Array(half);
  for (let i = 0; i < half; i++) mag[i] = Math.hypot(re[i], im[i]);
  // Frequency axis in [cycles/cm] equals wavenumber [cm^-1]
  const dv = 1 / (N * dx_cm); // spectral bin in cm^-1
  const vAxis = new Float64Array(half);
  for (let i = 0; i < half; i++) vAxis[i] = i * dv; // from 0 upward
  return { vAxis, mag };
}

// Estimate spectral resolution from mirror amplitude (Eq. ∆v ≈ 1/(4 L1))
function estimateResolutionNm(lambdaNm, mirrorAmp_um) {
  const L1_cm = mirrorAmp_um * 1e-4; // µm -> cm
  const dv = 1 / (4 * Math.max(L1_cm, 1e-9)); // cm^-1
  const v = nmToWavenumber(lambdaNm);
  const dLambda = (1e7 * dv) / (v * v);
  return { dv, dLambda };
}

export { ABSORPTION_MEDIA, SENSOR_MIN_NM, SENSOR_MAX_NM, VCSEL_NM, estimateResolutionNm, mapPdToAlpha };

export const defaults = {
  amplitude: 20, frequency: 0.1, samples: 1024, noise: 0.002, averages: 4,
  zeroFillFactor: 2, apodize: true,
  sources: {
    halogenMag: 1, halogenTempK: 3200,
    laserMag: 0, laserNm: 1532.8, laserWidth: 2,
    xenonMag: 0, xenonRipplePct: 0.05, xenonPeriodNm: 20, absorptionMedia: [],
  },
};

export function samplesRequired(amplitude) {
  // Resolve the shortest wavelength with at least two samples per cycle.
  const spacing = SENSOR_MIN_NM / 2000; // µm
  return 256 * Math.ceil((4 * amplitude / spacing + 1) / 256);
}

// The mirror travels from −A to +A. Light traverses each arm twice.
export function prepareScan(amplitude, samples, sources) {
  const extent = 2 * amplitude;
  const step = 2 * extent / (samples - 1);
  const opd = Float64Array.from({ length: samples }, (_, i) => i * step - extent);
  const cm = opd.map(x => x * 1e-4);
  const source = bandlimitSource(buildSourceMix(sources), SENSOR_MIN_NM, SENSOR_MAX_NM);
  const ir = computeInterferogram(cm, source);
  const si = cm.map(x => 1 + Math.cos(2 * Math.PI * VCSEL_WNUM * x));
  return { opd, dx: step * 1e-4, ir, si };
}

export function spectrumOf(signal, dx, apodize, zeroFillFactor, minNm = SENSOR_MIN_NM, maxNm = SENSOR_MAX_NM) {
  const { vAxis, mag } = interferogramToSpectrum(signal, dx, { apodize, zeroFillFactor });
  const wavelengths = [];
  const intensity = [];
  for (let i = vAxis.length - 1; i > 0; i--) {
    const nm = wavenumberToNm(vAxis[i]);
    if (nm >= minNm && nm <= maxNm) {
      wavelengths.push(nm);
      intensity.push(mag[i]);
    }
  }
  return { wavelengths, intensity };
}

export function initialFrame(scan) {
  return { scan, index: 0, phase: 0, ir: scan.ir, si: scan.si, completed: scan.ir };
}

// Phase is measured in half-cycles. Sample every crossed OPD bin, including
// the turning point if it falls between animation frames.
export function advance(frame, increment, noise, averages) {
  const { scan } = frame;
  const ir = frame.ir.slice();
  const si = frame.si.slice();
  const last = ir.length - 1;
  let index = frame.index;
  let completed = frame.completed;
  function collect(target) {
    const direction = Math.sign(target - index);
    while (index !== target) {
      index += direction;
      ir[index] += (scan.ir[index] + noise * (2 * Math.random() - 1) - ir[index]) / averages;
      si[index] += (scan.si[index] + noise * (2 * Math.random() - 1) - si[index]) / averages;
    }
  }
  const end = frame.phase + increment;
  for (let turn = Math.floor(frame.phase) + 1; turn <= end; turn++) {
    collect(turn % 2 ? last : 0);
    completed = ir.slice();
  }
  const phase = end % 2;
  collect(Math.round(last * (1 - Math.cos(Math.PI * phase)) / 2));
  return { scan, phase, index, ir, si, completed };
}
