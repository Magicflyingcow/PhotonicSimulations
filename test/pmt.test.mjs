import assert from "node:assert/strict";
import test from "node:test";
import {
  advance, countRate, createDetector, defaults, firstSweep, maxFlux,
  maxWindow, photonTravel, sampleRate, schedulePulse, transit,
} from "../src/pages/pmt/model.js";

const quiet = { ...defaults, flux: 0, noise: 0 };

function seededRandom() {
  let seed = 123;
  return () => {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
    return seed / 2 ** 32;
  };
}

test("overlapping pulses retain their subsample timing and add linearly", () => {
  const state = createDetector();
  const arrivals = [.01, .011, .034];
  for (const t of arrivals) schedulePulse(state, t, 1, quiet);
  advance(state, .5, quiet);
  state.history.forEach((v, i) => {
    const t = (i + 1) / sampleRate;
    const expected = arrivals.reduce((sum, start) => {
      const age = t - start;
      if (age < 0) return sum;
      return sum + Math.exp(-age / quiet.fall) - Math.exp(-age / quiet.rise);
    }, 0);
    assert.ok(Math.abs(expected - v) < 1e-12);
  });
});

test("threshold crossings respect dead time and sub-sample TTL widths", () => {
  const state = createDetector();
  const settings = { ...quiet, fall: .012, rise: .002, width: 1, deadTime: 100 };
  for (const t of [.01, .06, .15]) schedulePulse(state, t, .8, settings);
  advance(state, .3, settings);
  assert.equal(state.total, 2);
  assert.equal(countRate(state), 2);
  for (const pulse of state.triggers) assert.ok(Math.abs(pulse.end - pulse.start - .001) < 1e-12);
  advance(state, 1, settings);
  assert.equal(countRate(state), 0);
  assert.equal(state.total, 2);
});

test("QE gates photons while dark pulses bypass photon travel", () => {
  const random = seededRandom();
  const state = createDetector();
  advance(state, 1, { ...quiet, flux: 50, qe: 0 }, random);
  assert.ok(state.history.every(v => v === 0));
  const dark = createDetector();
  advance(dark, .5, { ...quiet, darkRate: 50, qe: 0 }, random);
  assert.ok(dark.triggers[0].start >= transit && dark.triggers[0].start < photonTravel + transit);
  const lit = createDetector();
  advance(lit, .9, { ...quiet, flux: 50, qe: 1 }, random);
  assert.ok(lit.triggers[0].start >= photonTravel + transit);
});

test("changing animation frame rate does not change the sampled signal", () => {
  const a = createDetector();
  const b = createDetector();
  const random = seededRandom();
  advance(a, 2, defaults, seededRandom());
  for (let i = 0; i < 32; i++) advance(b, 1 / 16, defaults, random);
  assert.deepEqual(a.history, b.history);
  assert.deepEqual(a.triggers, b.triggers);
});

test("the delay buffer stays bounded at maximum flux and retained history covers eight seconds", () => {
  const state = createDetector();
  const slots = state.pending.length;
  advance(state, 1, { ...quiet, flux: maxFlux, qe: 1 }, seededRandom());
  assert.equal(state.pending.length, slots);
  assert.ok(state.tracks.length < 20);
  assert.ok(state.history.at(-1) > 10000);
  advance(state, maxWindow + 1, quiet);
  assert.equal(state.history.length, sampleRate * maxWindow + 1);
  assert.equal(state.triggers.length, 0);
});

test("the initial sweep has measured pulses, a fresh detector is clear", () => {
  const state = firstSweep();
  assert.ok(state.history.length >= sampleRate * defaults.window);
  assert.ok(state.total > 0);
  assert.equal(createDetector().total, 0);
});
