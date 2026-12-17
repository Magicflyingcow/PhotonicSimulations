import test from "node:test";
import assert from "node:assert/strict";
import { compare, defaults, maxDark, maxPhotons, presets, simulate, summary, traces } from "../src/pages/snr/model.js";

function near(actual, expected) {
  assert.ok(Math.abs(actual - expected) < 1e-9 * Math.max(1, Math.abs(expected)), `${actual} vs ${expected}`);
}

test("one-second photon totals are independent of bin width and dark counts bypass QE", () => {
  for (const bins of [50, 1000, 5000]) {
    const { expected } = simulate({ ...defaults, bins, background: 100 });
    near(expected.signal, 1500);
    near(expected.dark, 60);
    near(expected.background, 30);
    near(expected.total, 1590);
    near(expected.snr, 1500 / Math.sqrt(1680));
    near(expected.poisson, 1500 / Math.sqrt(1590));
  }
});

test("zero flux and efficiency are finite with or without dark counts", () => {
  const empty = summary(0, 0, 0);
  assert.equal(empty.snr, 0);
  assert.equal(empty.poisson, 0);
  const blank = simulate({ ...defaults, photons: 0, dark: 0 });
  assert.deepEqual(blank.observed, empty);
  const { expected } = simulate({ ...defaults, qe: 0, background: 4000 });
  near(expected.total, defaults.dark);
  assert.equal(expected.snr, 0);
});

test("the presets agree across both views at matched detected background", () => {
  for (const preset of presets) {
    const settings = { ...defaults, ...preset, background: 500 };
    const { expected } = simulate(settings);
    const comparison = compare({ ...settings, background: settings.background * preset.qe / 100 });
    near(expected.signal, comparison.signal);
    near(expected.dark, preset.dark);
    near(expected.snr, comparison.snr);
  }
});

test("the same seed reproduces the entire flash and a new seed changes only the sample", () => {
  const original = simulate(defaults);
  const next = simulate({ ...defaults, seed: 0 });
  assert.deepEqual(simulate(defaults), original);
  assert.deepEqual(next.expected, original.expected);
  assert.notDeepEqual(next.observed, original.observed);
});

test("subtracted and raw traces use the same exposure, including after saturation", () => {
  const { data, expected, observed } = simulate({ ...defaults, photons: maxPhotons, saturation: true, background: 3000 });
  const raw = traces(data, false, true);
  const net = traces(data, true, true);
  const last = (lines, name) => lines.find(line => line.label === name).cumulative.at(-1);
  near(last(raw, "Simulated"), observed.total);
  near(last(raw, "Expected"), expected.total);
  near(last(net, "Simulated"), observed.total - expected.dark - expected.background);
  near(last(net, "Expected"), expected.signal);
  near(last(net, "Unsaturated"), maxPhotons * defaults.qe / 100);
  assert.ok(expected.signal < last(net, "Unsaturated"));
});

test("saturation applies the selected PMT or pixel model and leaves an ideal detector unchanged", () => {
  const pmt = simulate({ ...defaults, saturation: true, photons: 0, dark: 6e6 });
  near(pmt.expected.dark, 5.4e6);
  const sipm = simulate({ ...defaults, ...presets[4], saturation: true, photons: 0, dark: maxDark, bins: 50 });
  near(sipm.expected.dark, 50 * 229296 * (1 - Math.exp(-maxDark / (50 * 229296))));
  const ideal = simulate({ ...defaults, ...presets[3], photons: maxPhotons, saturation: true });
  near(ideal.expected.snr, Math.sqrt(maxPhotons));
});
