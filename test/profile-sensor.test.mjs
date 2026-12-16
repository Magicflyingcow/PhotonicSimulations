import assert from "node:assert/strict";
import test from "node:test";
import { createFrame, createNoise, displacement, period, sampleFrame, speckle } from "../src/pages/profile/sensor.js";

test("row and column profiles sum the same pixels, including the last row and column", () => {
  for (const n of [64, 128]) {
    const tile = new Float32Array(period ** 2);
    tile[0] = 0.25;
    tile[n - 1] = 0.5;
    tile[(n - 1) * period + n - 1] = 1;
    const frame = createFrame(n);
    sampleFrame(tile, frame, 0, 0, true);
    assert.equal(frame.rows[0], 0.75);
    assert.equal(frame.rows[n - 1], 1);
    assert.equal(frame.columns[0], 0.25);
    assert.equal(frame.columns[n - 1], 1.5);
    sampleFrame(tile, frame, n, n, false);
    assert.ok(frame.rows.every(v => v === 0));
    assert.ok(frame.columns.every(v => v === 0));
  }
});

test("both sampling modes wrap across negative and positive tile boundaries", () => {
  const tile = new Float32Array(period ** 2);
  tile[0] = 1;
  const frame = createFrame(2);
  sampleFrame(tile, frame, -0.25, period - 0.5, true);
  assert.deepEqual([...frame.pixels], [0.375, 0.125, 0.375, 0.125]);
  assert.deepEqual([...frame.columns], [0.75, 0.25]);
  assert.deepEqual([...frame.rows], [0.5, 0.5]);
  sampleFrame(tile, frame, -0.25, period - 0.6, false);
  assert.deepEqual([...frame.pixels], [0, 0, 1, 0]);
});

test("changing grain size is reversible and keeps intensity normalized", () => {
  const noise = createNoise();
  const fine = speckle(noise, 1);
  const coarse = speckle(noise, 8);
  assert.ok(fine.some((v, i) => v !== coarse[i]));
  assert.ok(coarse.every(v => v >= 0 && v <= 1));
  assert.ok(coarse.includes(1));
  assert.deepEqual(speckle(noise, 1), fine);
});

test("an axis can be stopped independently and amplitude is a percentage of the sensor", () => {
  assert.equal(displacement(Math.PI / 2, 0, 25, 128), 0);
  assert.equal(displacement(Math.PI / 2, 0.5, 25, 128), 32);
  assert.equal(displacement(-Math.PI / 2, 1, 50, 64), -32);
});
