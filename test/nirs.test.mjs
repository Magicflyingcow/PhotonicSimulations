import assert from "node:assert/strict";
import test from "node:test";
import { integrationTimes, readout, receiver } from "../src/pages/nirs/receiver.js";
import { diffuseProbe, reflectance } from "../src/pages/nirs/diffusion.js";
import {
  channels, duration, estimate, experiment, gripEnd, gripStart, hz, indexAt, phaseAt, transmit, unmix,
} from "../src/pages/nirs/model.js";

test("the three LEDs distinguish haemoglobin species and preserve the near-isosbestic channel", () => {
  assert.deepEqual(channels.map(c => c.nm), [760, 800, 850]);
  const high = transmit(65, 15), low = transmit(30, 50);
  assert.ok(high[0] > low[0]);
  assert.ok(high[2] < low[2]);
  assert.ok(Math.abs(high[1] / low[1] - 1) < .03);
});

test("the inverse recovers concentrations from independently specified calibrated currents", () => {
  const current = [
    7.68 * 10 ** (-5.04e-6 * (586 * 55 + 1548.52 * 25)),
    9.36 * 10 ** (-5.04e-6 * (816 * 55 + 761.72 * 25)),
    11.2 * 10 ** (-5.04e-6 * (1058 * 55 + 691.32 * 25)),
  ];
  const hb = unmix(current);
  assert.ok(Math.abs(hb.oxy - 55) < 1e-9);
  assert.ok(Math.abs(hb.deoxy - 25) < 1e-9);
  assert.ok(Math.abs(hb.saturation - 68.75) < 1e-9);
});

test("heart rate is estimated from measured pulses and a flat trace reports no beats", () => {
  for (const bpm of [50, 75, 120]) {
    const currents = Array.from({ length: 8 * hz }, (_, i) =>
      transmit(55 + 1.35 * Math.sin(2 * Math.PI * i * bpm / (60 * hz)), 25));
    const { result, beats } = estimate(currents);
    assert.ok(Math.abs(result.at(-1).bpm - bpm) < 1);
    assert.ok(beats.every(b => b.detected > b.index));
    assert.equal(result[beats[1].detected - 1].bpm, null);
  }
  const flat = estimate(Array(800).fill(transmit(55, 25)));
  assert.equal(flat.result.at(-1).bpm, null);
  assert.equal(flat.beats.length, 0);
});

test("the handgrip lowers local saturation and raises pulse rate before recovery", () => {
  const { samples, result } = experiment();
  const rest = result[indexAt(10)], grip = result[indexAt(35)], recovery = result.at(-1);
  assert.equal(samples.length, indexAt(duration) + 1);
  assert.deepEqual([0, gripStart, gripEnd, duration].map(phaseAt), [0, 1, 2, 2]);
  assert.ok(rest.saturation > grip.saturation + 15 && recovery.saturation > grip.saturation + 15);
  assert.ok(grip.bpm > rest.bpm + 15 && grip.bpm > recovery.bpm + 15);
  assert.ok(grip.average[0] < rest.average[0] && grip.average[2] > rest.average[2]);
  const i = indexAt(35);
  const average = samples.slice(i - hz + 1, i + 1).reduce((sum, s) => sum + s.current[1] / hz, 0);
  assert.ok(Math.abs(average - grip.average[1]) < 1e-10);
  assert.ok(Math.abs(grip.relative[1] - 100 * (samples[i].current[1] / average - 1)) < 1e-10);
});

test("estimators stay finite and track the synthetic input at both extremes of the controls", () => {
  for (const effort of [0, 100]) for (const rate of [50, 100]) {
    const { samples, result } = experiment(effort, rate, .25);
    let pulseError = 0, oxygenError = 0;
    for (let i = indexAt(0); i < samples.length; i++) {
      assert.ok(samples[i].current.every(v => v > 0));
      assert.ok(Number.isFinite(result[i].bpm));
      pulseError += Math.abs(samples[i].rate - result[i].bpm);
      oxygenError += Math.abs(samples[i].saturation - result[i].saturation);
    }
    assert.ok(pulseError / (duration * hz) < 3);
    assert.ok(oxygenError / (duration * hz) < .5);
  }
});

test("diffusion dipole returns flux per unit area and the detector converts it to µA", () => {
  // Matched boundary, 20 mm radius, µa = .01 mm⁻¹ and µs′ = 1 mm⁻¹.
  const flux = reflectance(20, .01, 1);
  assert.ok(Math.abs(flux - 4.42427269935e-6) < 1e-16);
  const probe = diffuseProbe(channels, 20);
  const oxy = (.01 - .002) / (Math.LN10 * 1e-7 * 816);
  assert.ok(Math.abs(probe.measure(oxy, 0)[1] - flux * 4 * 1000 * .52) < 1e-12);
  for (const invalid of [9, 41, NaN, Infinity]) {
    assert.throws(() => diffuseProbe(channels, invalid), RangeError);
  }
});

test("wider spacing reduces each return and increases its differential pathlength", () => {
  let previous;
  for (let mm = 10; mm <= 40; mm++) {
    const probe = diffuseProbe(channels, mm);
    const current = probe.measure(55, 25);
    const paths = current.map((value, i) => probe.pathLength(value, i));
    for (let i = 0; i < channels.length; i++) {
      assert.ok(current[i] > 0 && paths[i] > mm);
      if (previous) {
        assert.ok(current[i] < previous.current[i]);
        assert.ok(paths[i] > previous.paths[i]);
      }
    }
    const hb = unmix(current, probe);
    assert.ok(Math.abs(hb.oxy - 55) < .001);
    assert.ok(Math.abs(hb.deoxy - 25) < .001);
    previous = { current, paths };
  }
});

test("reflectance recovers a common exercise across probe spacings and noise settings", () => {
  const reference = experiment(100, 72, 0);
  assert.equal(reference.probe, null);
  for (const mm of [10, 25, 40]) for (const ms of [0, ...integrationTimes]) {
    const { samples, result, probe } = experiment(100, 72, ms, mm);
    const rest = result[indexAt(10)], grip = result[indexAt(35)];
    assert.ok(grip.average[0] < rest.average[0] && grip.average[2] > rest.average[2]);
    assert.ok(grip.saturation < rest.saturation - 20 && grip.bpm > rest.bpm + 20);
    let error = 0;
    for (let i = indexAt(0); i < samples.length; i++) {
      assert.equal(samples[i].saturation, reference.samples[i].saturation);
      assert.ok(samples[i].current.every(Number.isFinite));
      if (!ms) {
        const raw = unmix(samples[i].current, probe);
        assert.ok(Math.abs(raw.saturation - samples[i].saturation) < .001);
      }
      assert.ok(Number.isFinite(result[i].bpm));
      error += Math.abs(result[i].saturation - samples[i].saturation);
    }
    // The trailing 100 ms estimator lags the instantaneous input even
    // with noise disabled. The weakest 40 mm channel is near the floor.
    const limit = mm === 40 && ms ? 1.2 : .5;
    assert.ok(error / (duration * hz) < limit);
  }
});

test("noise power follows shot, thermal and amplifier terms in SI units", () => {
  const detector = receiver(1, 25);
  assert.equal(detector.bandwidth, 500);
  assert.equal(detector.feedback, 1e8);
  const thermal = 4 * 1.380649e-23 * 298.15 * (1e-9 + 1e-8);
  const floor = 2 * 1.602176634e-19 * 30e-12 + thermal + (3e-15) ** 2;
  assert.ok(Math.abs(detector.rms(0) * 1e-6 - Math.sqrt(500 * floor)) < 1e-24);
  for (const ms of integrationTimes) {
    const r = receiver(ms, 25);
    assert.ok(ms * channels.length <= 1000 / hz);
    const variance = (r.rms(.001) * 1e-6) ** 2;
    const expected = (2 * 1.602176634e-19 * 1e-9 + floor) / (2 * ms * 1e-3);
    assert.ok(Math.abs(variance / expected - 1) < 1e-12);
  }
  assert.ok(receiver(1, null).rms(0) > receiver(1, 10).rms(0));
  assert.ok(receiver(1, 10).rms(0) > detector.rms(0));
  assert.throws(() => receiver(4, 25), RangeError);
  assert.equal(readout(receiver(0, null))(4), 4);
});

test("seeded readout is unbiased and matches the expected RMS from dark to transmission", () => {
  for (const [mm, signal] of [[40, 0], [40, 1e-5], [10, .17], [null, 4]]) {
    const detector = receiver(1, mm);
    const sample = readout(detector), replay = readout(detector);
    const n = 30000;
    let sum = 0, squares = 0, cross = 0, last = 0;
    for (let i = 0; i < n; i++) {
      const value = sample(signal);
      assert.equal(value, replay(signal));
      const z = (value - signal) / detector.rms(signal);
      sum += z;
      squares += z ** 2;
      cross += last * z;
      last = z;
    }
    assert.ok(Math.abs(sum / n) < .02);
    assert.ok(Math.abs(Math.sqrt(squares / n) - 1) < .02);
    assert.ok(Math.abs(cross / n) < .02);
  }
});

test("shorter exposure increases noise without changing the noiseless exercise", () => {
  const ideal = experiment(100, 72, 0, 40);
  const short = experiment(100, 72, .25, 40);
  const long = experiment(100, 72, 1, 40);
  assert.ok(short.samples.some(s => s.current[0] < 0));
  for (let i = indexAt(0); i < ideal.samples.length; i++) {
    const baseline = ideal.samples[i].current[0];
    const delta = short.samples[i].current[0] - baseline;
    assert.ok(Math.abs(delta - 2 * (long.samples[i].current[0] - baseline)) < 1e-16);
    assert.ok(short.result[i].relative.every(Number.isFinite));
    assert.ok(Number.isFinite(short.result[i].saturation));
  }
});
