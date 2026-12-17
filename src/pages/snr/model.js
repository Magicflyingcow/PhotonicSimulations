// One-second chemiluminescence example. Efficiencies and saturation
// parameters follow the original simulation's 420 nm presets.
export const presets = [
  { name: "H11870-64", qe: 25.10, dark: 60, model: "pmt" },
  { name: "R1924P-700", qe: 30.67, dark: 75, model: "pmt" },
  { name: "R3550P-600", qe: 25.91, dark: 30, model: "pmt" },
  { name: "Ideal detector", qe: 100, dark: 0, model: "none" },
  { name: "SiPM array · S14161-6050HS-04", qe: 50, dark: 99750000, model: "sipm" },
];

export const defaults = {
  photons: 5000, background: 0, qe: 30, dark: 60, bins: 1000,
  seed: 12345, model: "pmt", saturation: false,
};

export const maxPhotons = 20_000_000;
export const maxDark = 200_000_000;
const pixels = 229296;
const deadSeconds = (1 / 0.9 - 1) / 6e6;

export function summary(signal, background, dark) {
  const total = signal + background + dark;
  return {
    signal, background, dark, total,
    poisson: total > 0 ? signal / Math.sqrt(total) : 0,
    snr: total > 0 ? signal / Math.sqrt(signal + 2 * (background + dark)) : 0,
  };
}

// In comparison mode background is already a detected count.
export function compare({ photons, qe, background, dark }) {
  return summary(photons * qe / 100, background, dark);
}

// Integral of (1 - exp(-t / rise)) * exp(-t / decay). Integrating each
// bin keeps the photon budget constant when the display resolution changes.
function integral(t) {
  const rise = .03, decay = .25;
  const combined = rise * decay / (rise + decay);
  return -decay * Math.expm1(-t / decay) + combined * Math.expm1(-t / combined);
}
const area = integral(1);

function efficiency(total, settings) {
  if (!settings.saturation || !total) return 1;
  if (settings.model === "sipm") return -pixels * Math.expm1(-total / pixels) / total;
  if (settings.model === "pmt") return 1 / (1 + total * settings.bins * deadSeconds);
  return 1;
}

function generator(seed) {
  let state = seed >>> 0;
  return () => {
    state = (1664525 * state + 1013904223) >>> 0;
    return state / 4294967296;
  };
}

function poisson(mean, random) {
  if (mean <= 0) return 0;
  // Retain the original high-count Gaussian approximation.
  if (mean > 60) {
    const z = Math.sqrt(-2 * Math.log(Math.max(1e-12, random()))) * Math.cos(2 * Math.PI * random());
    return Math.max(0, Math.round(mean + Math.sqrt(mean) * z));
  }
  const limit = Math.exp(-mean);
  let n = 0, product = 1;
  do {
    product *= random();
    n++;
  } while (product > limit);
  return n - 1;
}

export function simulate(settings) {
  const { bins, photons, background, dark, qe, seed } = settings;
  const random = generator(seed);
  const b = background * qe / 100 / bins;
  const d = dark / bins;
  const data = [];
  let signal = 0, optical = 0, noise = 0;
  let counted = 0, stray = 0, thermal = 0;
  let start = 0;
  for (let i = 0; i < bins; i++) {
    const end = integral((i + 1) / bins) / area;
    const reference = photons * qe / 100 * (end - start);
    start = end;
    const factor = efficiency(reference + b + d, settings);
    const sMean = reference * factor, bMean = b * factor, dMean = d * factor;
    const sObs = poisson(sMean, random), dObs = poisson(dMean, random), bObs = poisson(bMean, random);
    signal += sMean;
    optical += bMean;
    noise += dMean;
    counted += sObs;
    stray += bObs;
    thermal += dObs;
    data.push({
      signal: sMean, dark: dMean, background: bMean,
      observed: sObs + dObs + bObs, reference, baseline: b + d,
    });
  }
  return {
    data,
    expected: summary(signal, optical, noise),
    observed: summary(counted, stray, thermal),
  };
}

// Subtraction is a display option. Never resample the seeded observation.
export function traces(data, subtract, saturated) {
  const series = [
    { label: "Simulated", color: "#554479", bars: true, read: p => subtract ? p.observed - p.dark - p.background : p.observed },
    { label: "Expected", color: "#a4462e", read: p => subtract ? p.signal : p.signal + p.dark + p.background },
  ];
  if (saturated) series.push({ label: "Unsaturated", color: "#363d57", dashed: true, read: p => subtract ? p.reference : p.reference + p.baseline });
  if (!subtract) series.push(
    { label: "Signal", color: "#7558a0", dashed: true, read: p => p.signal },
    { label: "Dark", color: "#10685e", read: p => p.dark },
    { label: "Background", color: "#95600b", read: p => p.background },
  );
  return series.map(({ read, ...style }) => {
    let sum = 0;
    const values = data.map(read);
    const cumulative = values.map(v => (sum += v));
    return { ...style, values, cumulative };
  });
}
