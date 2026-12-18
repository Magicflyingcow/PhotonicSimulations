import { defaultIntegration, readout, receiver } from "./receiver.js";
import { diffuseProbe } from "./diffusion.js";

// Molar extinction coefficients in cm⁻¹ M⁻¹, HbO₂ and Hb respectively.
// Scott Prahl, https://omlc.org/spectra/hemoglobin/summary.html
// Responsivities (A/W) and static tissue transmission are illustrative.
export const channels = [
  { nm: 760, oxy: 586, deoxy: 1548.52, colour: "#b32c60", response: .48, tissue: .016 },
  { nm: 800, oxy: 816, deoxy: 761.72, colour: "#365ec5", response: .52, tissue: .018 },
  { nm: 850, oxy: 1058, deoxy: 691.32, colour: "#007b72", response: .56, tissue: .020 },
];
export const hz = 100; // aligned samples per second, per LED
export const duration = 60;
export const history = 8; // seconds of resting signal to initialise the estimator
export const gripStart = 12, gripEnd = 36;
export const phases = [
  { name: "Rest", start: 0 },
  { name: "Handgrip", start: gripStart },
  { name: "Recovery", start: gripEnd },
];
export const phaseAt = t => t < gripStart ? 0 : t < gripEnd ? 1 : 2;
export const indexAt = t => Math.round((history + t) * hz);
const pathCm = 1.4 * 3.6; // thickness × assumed differential pathlength factor
const reference = channels.map(c => 1000 * c.response * c.tissue); // 1 mW, µA

// Concentrations in µmol/L. Calibrating out non-haemoglobin attenuation
// makes an absolute inversion possible in this simplified model.
export function transmit(oxy, deoxy) {
  return channels.map((c, i) =>
    reference[i] * 10 ** (-pathCm * 1e-6 * (c.oxy * oxy + c.deoxy * deoxy)));
}

// Solve the overdetermined Beer–Lambert equations by least squares.
const oo = channels.reduce((s, c) => s + c.oxy ** 2, 0);
const dd = channels.reduce((s, c) => s + c.deoxy ** 2, 0);
const od = channels.reduce((s, c) => s + c.oxy * c.deoxy, 0);
const det = oo * dd - od * od;
export function unmix(currents, probe) {
  let o = 0, d = 0;
  for (let i = 0; i < channels.length; i++) {
    const absorbance = probe
      ? probe.absorption(currents[i], i)
      : -Math.log10(currents[i] / reference[i]) * 1e6 / pathCm;
    o += absorbance * channels[i].oxy;
    d += absorbance * channels[i].deoxy;
  }
  const oxy = (o * dd - d * od) / det;
  const deoxy = (d * oo - o * od) / det;
  return { oxy, deoxy, total: oxy + deoxy, saturation: 100 * oxy / (oxy + deoxy) };
}

function response(t, rise, fall) {
  if (t < gripStart) return 0;
  const load = 1 - Math.exp(-(Math.min(t, gripEnd) - gripStart) / rise);
  return load * Math.exp(-Math.max(0, t - gripEnd) / fall);
}

// Build the input and detector data independently of their analysis.
function generate(effort, restingRate, detector, probe) {
  const measure = probe?.measure ?? transmit;
  const sample = readout(detector);
  let phase = 0;
  const load = effort / 100;
  return Array.from({ length: indexAt(duration) + 1 }, (_, i) => {
    const t = i / hz - history;
    const breathing = Math.sin(2 * Math.PI * .23 * t);
    const rate = restingRate + 34 * load * response(t, 7, 9) + 1.5 * breathing;
    phase = (phase + rate / (60 * hz)) % 1;
    const u = phase / .15;
    const pulse = u ** 2 * Math.exp(2 * (1 - u)) + .16 * Math.exp(-(((phase - .45) / .085) ** 2));
    const recovery = Math.max(0, t - gripEnd);
    const saturation = 71 + .45 * breathing - 31 * load * response(t, 8, 4.5)
      + load * 7 * (recovery / 9) * Math.exp(1 - recovery / 9);
    const tissue = 80 * (1 + .003 * breathing + .015 * load * response(t, 4, 6));
    const arterial = 2.4 * pulse;
    const oxy = tissue * saturation / 100 + .98 * arterial;
    const total = tissue + arterial;
    const current = measure(oxy, total - oxy).map(sample);
    return { t, pulse, rate, saturation: 100 * oxy / total, current };
  });
}

// Causal analysis. Only the three measured current streams enter here.
// Smooth total Hb over another 50 ms and track a slow baseline.
// Count a systolic peak only after the signal has fallen again.
export function estimate(currents, probe) {
  const windowSize = hz / 10; // trailing 100 ms, also used for the ideal trace
  const beats = [];
  const result = [];
  const recent = [];
  let baseline, peak = null, interval = null;
  const mean = [0, 0, 0];
  const sum = [0, 0, 0];
  currents.forEach((current, i) => {
    // Average before the nonlinear inversion to limit bias at low light.
    // Keep the original samples for the Current and Pulse displays.
    const filtered = current.map((v, j) => {
      sum[j] += v - (currents[i - windowSize]?.[j] ?? 0);
      return sum[j] / Math.min(windowSize, i + 1);
    });
    const hb = unmix(filtered, probe);
    recent.push(hb.total);
    if (recent.length > 5) recent.shift();
    const smooth = recent.reduce((sum, v) => sum + v, 0) / recent.length;
    baseline ??= smooth;
    baseline += (smooth - baseline) / hz;
    const ac = smooth - baseline;
    if (ac > .55 && (!peak || ac > peak.ac)) peak = { ac, i };
    if (peak && ac < .18) {
      const prev = beats.at(-1);
      if (prev === undefined || peak.i - prev.index > .33 * hz) {
        beats.push({ index: peak.i, detected: i });
        const n = Math.min(3, beats.length - 1);
        if (n) interval = (peak.i - beats.at(-1 - n).index) / (n * hz);
      }
      peak = null;
    }
    if (beats.length && i - beats.at(-1).index > 2 * hz) interval = null;
    const average = current.map((v, j) => {
      mean[j] += (v - (currents[i - hz]?.[j] ?? 0)) / hz;
      return mean[j] * hz / Math.min(hz, i + 1);
    });
    const relative = current.map((v, j) => 100 * (v / average[j] - 1));
    result.push({ ...hb, interval, bpm: interval ? 60 / interval : null, relative, average });
  });
  return { result, beats };
}

export function experiment(effort = 70, restingRate = 72, integrationMs = defaultIntegration, separation = null) {
  const probe = separation === null ? null : diffuseProbe(channels, separation);
  const detector = receiver(integrationMs, separation);
  const samples = generate(effort, restingRate, detector, probe);
  const { result, beats } = estimate(samples.map(s => s.current), probe);
  return { samples, result, beats, probe, detector };
}
