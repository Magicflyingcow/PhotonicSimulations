import { spectrumOf } from "./model.js";

export const components = [
  { name: "Blue", nm: 450, color: "#3467a1", amplitude: .95 },
  { name: "Green", nm: 550, color: "#237651", amplitude: .75 },
  { name: "Red", nm: 650, color: "#bd422e", amplitude: .60 },
];

export const visibleBand = [400, 700];
export const sampleCount = 512;

export function superpose(extent, amplitudes) {
  const step = 2 * extent / sampleCount; // OPD in µm
  const opd = Float64Array.from({ length: sampleCount + 1 }, (_, i) => (i - sampleCount / 2) * step);
  const sum = new Float64Array(opd.length);
  const waves = components.map(({ nm }, i) => {
    // Only the oscillating part of the detector signal is shown.
    const signal = opd.map(x => amplitudes[i] * Math.cos(2 * Math.PI * x * 1000 / nm));
    signal.forEach((value, j) => { sum[j] += value; });
    return signal;
  });
  return { opd, waves, sum, step };
}

export function visibleSpectrum(signal, step) {
  // Hann window gain is (N - 1) / 2. Double the positive-frequency
  // magnitudes to recover the amplitude of a real cosine.
  const { wavelengths, intensity } = spectrumOf(signal, step * 1e-4, true, 8, ...visibleBand);
  return { wavelengths, intensity: intensity.map(value => value * 4 / (signal.length - 1)) };
}
