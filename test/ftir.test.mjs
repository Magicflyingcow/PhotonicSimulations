import assert from "node:assert/strict";
import test from "node:test";
import { components, superpose, visibleSpectrum } from "../src/pages/ftir/fourier.js";
import {
  advance, defaults, estimateResolutionNm, initialFrame, prepareScan, samplesRequired, spectrumOf,
} from "../src/pages/ftir/model.js";

const scan = prepareScan(20, 1024, defaults.sources);

test("OPD is twice displacement and the ideal interferogram is symmetric", () => {
  assert.equal(scan.opd[0], -40);
  assert.equal(scan.opd.at(-1), 40);
  for (let i = 0; i < scan.ir.length / 2; i++) {
    assert.ok(Math.abs(scan.ir[i] - scan.ir.at(-i - 1)) < 1e-10);
  }
  assert.ok(estimateResolutionNm(1532.8, 100).dLambda < estimateResolutionNm(1532.8, 20).dLambda);
});

test("a scan crosses both turning points even when a frame skips the endpoint", () => {
  const start = initialFrame(scan);
  const outbound = advance(start, .8, 0, 1);
  assert.equal(outbound.completed, scan.ir);
  const returning = advance(outbound, .4, 0, 1);
  assert.notEqual(returning.completed, scan.ir);
  assert.deepEqual(returning.completed, scan.ir);
  assert.equal(returning.index, outbound.index);
  const next = advance(returning, .8, 0, 1);
  assert.equal(next.index, 0);
  assert.notEqual(next.completed, returning.completed);
  assert.equal(start.phase, 0);
});

test("the measured laser peak survives a non-power-of-two scan and zero-filling", () => {
  const laser = prepareScan(80, 768, { ...defaults.sources, halogenMag: 0, laserMag: 1, laserNm: 1620 });
  for (const factor of [1, 2, 4]) {
    const { wavelengths, intensity } = spectrumOf(laser.ir, laser.dx, true, factor);
    const peak = wavelengths[intensity.indexOf(Math.max(...intensity))];
    assert.ok(Math.abs(peak - 1620) < 5);
    assert.ok(wavelengths.every((nm, i) => !i || nm > wavelengths[i - 1]));
  }
});

test("sources and absorbers change the measurement without moving the reference", () => {
  const water = prepareScan(20, 1024, { ...defaults.sources, absorptionMedia: ["water"] });
  assert.deepEqual(water.si, scan.si);
  assert.notDeepEqual(water.ir, scan.ir);
  const dark = prepareScan(20, 1024, { ...defaults.sources, halogenMag: 0 });
  assert.ok(dark.ir.every(v => v === 0));
});

test("recommended sampling resolves the shortest wavelength at maximum mirror travel", () => {
  assert.equal(samplesRequired(20), 256);
  assert.equal(samplesRequired(200), 1536);
  const full = prepareScan(200, samplesRequired(200), defaults.sources);
  assert.ok(full.dx * 1e4 <= .55);
});

test("the Fourier guide adds the selected waves at each path difference", () => {
  const { opd, waves, sum } = superpose(6, [1, 0, .5]);
  const center = (opd.length - 1) / 2;
  assert.equal(opd[center], 0);
  assert.equal(sum[center], 1.5);
  assert.ok(waves[1].every(v => v === 0));
  assert.ok(sum.every((v, i) => v === waves[0][i] + waves[2][i]));
});

test("each isolated signal produces a peak at its own visible wavelength", () => {
  for (const [i, component] of components.entries()) {
    const amplitudes = components.map((_, j) => i === j ? .8 : 0);
    const { sum, step } = superpose(6, amplitudes);
    const { wavelengths, intensity } = visibleSpectrum(sum, step);
    const max = Math.max(...intensity);
    assert.ok(Math.abs(wavelengths[intensity.indexOf(max)] - component.nm) < 2);
    assert.ok(Math.abs(max - .8) < .01);
  }
});

test("a longer scan narrows peaks and disabling every wave clears the spectrum", () => {
  const width = extent => {
    const { sum, step } = superpose(extent, [0, 1, 0]);
    const { wavelengths, intensity } = visibleSpectrum(sum, step);
    const halfHeight = wavelengths.filter((_, i) => intensity[i] >= .5);
    return halfHeight.at(-1) - halfHeight[0];
  };
  assert.ok(width(10) < width(2));
  const { sum, step } = superpose(6, [0, 0, 0]);
  assert.ok(visibleSpectrum(sum, step).intensity.every(v => v === 0));
});
