import assert from "node:assert/strict";
import test from "node:test";
import {
  acquire, advance, changeSensor, columns, depthStep, expose, lateralMm, maxNm, minNm, maxPixels,
  depthLimit, readSensor, reconstruct, resolutionUm, retina, rows, sensor, source, spectralPitch, wavelength,
} from "../src/pages/oct/model.js";

test("the 2,048-pixel sensor sees a 50 nm FWHM source centred on 850 nm", () => {
  assert.equal(source.length, 2048);
  const spacing = spectralPitch(maxPixels);
  const peak = source.indexOf(Math.max(...source));
  assert.ok(Math.abs(wavelength(peak, maxPixels) - 850) < spacing);
  assert.ok(Math.abs(source.filter(v => v >= .5).length * spacing - 50) < spacing);
  assert.ok(Math.abs(resolutionUm - 4.62) < .01);
  assert.ok(reconstruct(source).every(db => db <= -170));
});

test("the round-trip spectral fringes of a reflector reconstruct at its physical depth", () => {
  // Generate a wavelength-domain signal independently of the forward model.
  for (const um of [62, 340, 725]) {
    const signal = source.map((power, i) => {
      const nm = wavelength(i, maxPixels);
      return power * (1 + .02 * Math.cos(4 * Math.PI * 1.38 * um * 1000 / nm));
    });
    const depth = reconstruct(signal);
    const peak = depth.indexOf(Math.max(...depth));
    assert.ok(Math.abs(peak * depthStep - um) < depthStep);
  }
});

test("shorter exposures increase normalised noise for the same retinal scatterers", () => {
  const scatterers = retina(121);
  const ideal = expose(scatterers, 0, 121);
  const power = rate => expose(scatterers, rate, 121)
    .reduce((sum, v, i) => sum + (v - ideal[i]) ** 2, 0);
  assert.ok(Math.abs(power(100) / power(25) - 4) < .01);
});

test("changing speed preserves acquired columns and partial line timing", () => {
  const scan = { position: 0, lines: [] };
  assert.equal(advance(scan, 150, 10), 1);
  const first = scan.lines[0];
  assert.equal(advance(scan, 5, 100), 2);
  assert.equal(scan.lines[0], first);
  assert.equal(first.rate, 10);
  assert.equal(scan.lines[1].rate, 100);
  assert.equal(advance(scan, 0, 120), 2);
  assert.equal(advance(scan, 5100, 100), 512);
  assert.equal(advance(scan, 100, 100), columns);
  assert.equal(lateralMm(0), -3);
  assert.equal(lateralMm(columns - 1), 3);
  assert.ok(scan.lines.every(line => line.depth.length === rows && line.depth.every(Number.isFinite)));
  assert.deepEqual(scan.lines.at(-1), acquire(columns - 1, 100));
});

test("changing pixel pitch preserves the sensor edges and integrated spectrum", () => {
  const mean = samples => samples.reduce((sum, value) => sum + value, 0) / samples.length;
  for (const size of [128, 256, 512, 777, 1024, 2047, 2048]) {
    const { reference } = sensor(size);
    const half = spectralPitch(size) / 2;
    assert.equal(reference.length, size);
    assert.ok(Math.abs(wavelength(0, size) - half - minNm) < 1e-10);
    assert.ok(Math.abs(wavelength(size - 1, size) + half - maxNm) < 1e-10);
    assert.ok(Math.abs(mean(source) - mean(reference)) < 1e-12);
    assert.ok(reconstruct(reference).every(value => value <= -170));
  }
  for (const bad of [127, 2049, 256.5, NaN]) assert.throws(() => sensor(bad), RangeError);
});

test("wider pixels reduce depth range and fringe contrast without shifting a shallow reflector", () => {
  const signal = source.map((power, i) =>
    power * (1 + .04 * Math.cos(4 * Math.PI * 1.38 * 60 * 1000 / wavelength(i, maxPixels))));
  let lastPeak = -Infinity;
  for (const size of [128, 256, 513, 1024, 2048]) {
    const depths = reconstruct(readSensor(signal, size));
    const peak = Math.max(...depths);
    assert.ok(Math.abs(depths.indexOf(peak) * depthStep - 60) < depthStep);
    assert.equal(depths.length, Math.min(rows, Math.ceil(size / 2)));
    assert.ok(peak > lastPeak);
    lastPeak = peak;
  }
  assert.equal(depthLimit(128) * 16, depthLimit(2048));
});

test("changing sensors preserves the scan position, exposures and subsequent acquisition", () => {
  const scan = { position: 0, lines: [], camera: sensor() };
  advance(scan, 125, 20);
  advance(scan, 20, 100);
  const reduced = changeSensor(scan, 128);
  assert.equal(reduced.position, 4.5);
  assert.deepEqual(reduced.lines.map(line => line.rate), [20, 20, 100, 100]);
  assert.deepEqual(changeSensor(reduced, 2048).lines, scan.lines);
  assert.equal(advance(reduced, 5, 100), 5);
  assert.ok(reduced.lines.every(line => line.raw.length === 128 && line.depth.length === 64));
});
