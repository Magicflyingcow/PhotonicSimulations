import assert from "node:assert/strict";
import test from "node:test";
import {
  minRate, maxRate, positionOf, rateAt, resolvePulses, response, timing,
} from "../src/pages/linearity/model.js";

test("the model loses half the counts when the mean interval equals the resolution", () => {
  const result = response(40e6, 25);
  assert.equal(result.measured, 20e6);
  assert.equal(result.missed, 20e6);
  assert.equal(result.deviation, -50);
  assert.equal(result.corrected, 40e6);
});

test("the correction recovers the input across the rate and resolution controls", () => {
  for (let tau = 5; tau <= 100; tau++) {
    let previous = 0;
    for (let step = 0; step <= 500; step++) {
      const input = rateAt(step / 500, true);
      const { measured, corrected, deviation } = response(input, tau);
      assert.ok(measured > previous && measured < 1e9 / tau);
      assert.ok(Math.abs(corrected - input) / input < 1e-12);
      assert.ok(deviation > -100 && deviation <= 0);
      previous = measured;
    }
  }
  assert.ok(response(maxRate, 100).deviation < -90);
});

test("both response and deviation plot coordinates map back to the selected rate", () => {
  for (const log of [false, true]) {
    for (const rate of [minRate, 3.9e5, 1e6, 20e6, maxRate]) {
      const fraction = positionOf(rate, log);
      assert.ok(fraction >= 0 && fraction <= 1);
      assert.equal(Math.round(rateAt(fraction, log)), rate);
    }
  }
});

test("missed pulses do not restart the dead time", () => {
  const pulses = resolvePulses([0, 24, 25, 30, 49, 50], 25);
  assert.deepEqual(pulses.map(p => p.counted), [true, false, true, false, false, true]);
});

test("pulse pairs at the resolution boundary count twice, including after rate conversion", () => {
  for (let tau = 10; tau <= 100; tau++) {
    const rate = 1e9 / tau;
    assert.equal(timing(rate, tau, true).counts, 2);
    assert.equal(timing(rate * 1.00001, tau, true).counts, 1);
  }
});

test("the pulse examples retain real spacing at both input limits", () => {
  for (const rate of [minRate, maxRate]) {
    const pair = timing(rate, 100, true);
    assert.equal(pair.pulses[1].time - pair.pulses[0].time, 1e9 / rate);
    const train = timing(rate, 100, false);
    assert.equal(train.pulses.length * 1e9 / train.duration, rate);
    assert.ok(train.pulses.every(p => p.time >= 0 && p.time < train.duration));
    assert.equal(train.counts, rate === minRate ? 10 : 1);
  }
});
