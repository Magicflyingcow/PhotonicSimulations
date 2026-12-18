import assert from "node:assert/strict";
import test from "node:test";
import {
  acquire, advance, changeSensor, columns, depthStep, expose, lateralMm, maxNm, minNm, maxPixels,
  balancedSweep, sweptDepth, sweptSource,
  lineAt, newScan, playbackSeconds, reprocess, sliceMm, volumeSlices,
  depthLimit, readSensor, reconstruct, resolutionUm, retina, rows, sensor, source, spectralPitch, wavelength,
} from "../src/pages/oct/model.js";

test("the 2,048-pixel sensor sees a 50 nm FWHM source centred on 850 nm", () => {
  assert.equal(source.length, 2048);
  const spacing = spectralPitch(maxPixels);
  const peak = source.indexOf(Math.max(...source));
  assert.ok(Math.abs(wavelength(peak, maxPixels) - 850) < spacing);
  assert.ok(Math.abs(source.filter(v => v >= .5).length * spacing - 50) < spacing);
  assert.ok(Math.abs(resolutionUm(50) - 4.62) < .01);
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

test("SLD width changes the source and the measured axial response at fixed centre", () => {
  const re = new Float64Array(maxPixels), im = re.slice();
  re[80] = .02;
  let previousWidth = Infinity;
  for (const bandwidth of [10, 30, 50, 100]) {
    const camera = sensor(1024, bandwidth);
    assert.equal(camera.spectrum[1023], camera.spectrum[1024]);
    const fwhm = camera.reference.filter(v => v >= .5).length * spectralPitch(1024);
    assert.ok(Math.abs(fwhm - bandwidth) <= spectralPitch(1024));
    assert.ok(Math.abs(resolutionUm(bandwidth) * bandwidth - 231) < 1);
    const field = expose({ re, im }, 0, 0, camera.spectrum);
    const depth = reconstruct(readSensor(field, 1024), camera.reference);
    const peak = Math.max(...depth);
    const width = depth.filter(v => v > peak - 6).length;
    assert.equal(depth.indexOf(peak), 80);
    assert.ok(width < previousWidth);
    previousWidth = width;
  }
  assert.throws(() => sensor(512, 0), RangeError);
});

test("playback speed scales elapsed time without changing exposure or signal", () => {
  const fast = newScan(50), slow = newScan(50);
  advance(fast, 10, 50, 16);
  advance(slow, 640, 50, .25);
  assert.equal(fast.lines.length, 9);
  assert.deepEqual(fast, slow);
  assert.equal(playbackSeconds(50, 16, volumeSlices), 10.88);
});

test("the raster advances across independent B-scans and the centre is the 2D section", () => {
  const camera = sensor(512, 30);
  const scan = newScan(70, camera, volumeSlices);
  assert.equal(sliceMm(0, volumeSlices), -2);
  assert.equal(sliceMm(16, volumeSlices), 2);
  assert.equal(advance(scan, 320, 100, 16), columns + 1);
  assert.notDeepEqual(scan.lines[0].depth, scan.lines[columns].depth);
  assert.deepEqual(lineAt(scan, columns), acquire(0, 100, camera, -1.75));
  assert.equal(scan.lines[0].raw, undefined);
  assert.equal(sliceMm(8, volumeSlices), 0);
  assert.deepEqual(acquire(256, 70, camera, sliceMm(8, volumeSlices)), acquire(256, 70, camera));
  const target = { ...scan, camera: sensor(128, 80), lines: [] };
  reprocess(scan, target, 5);
  assert.equal(target.lines.length, 5);
  reprocess(scan, target, 600);
  assert.equal(target.lines.length, columns + 1);
  assert.equal(target.lines[0].rate, 70);
  assert.deepEqual(lineAt(target, columns), acquire(0, 100, target.camera, -1.75));
  assert.equal(target.lines[columns].depth.length, 64);
});

test("bandwidth and sensor changes preserve acquisition rates and allow recovery", () => {
  const scan = newScan(10, sensor(777));
  advance(scan, 50, 120);
  const narrow = changeSensor(scan, 777, 10);
  assert.notDeepEqual(narrow.lines[0].depth, scan.lines[0].depth);
  assert.deepEqual(narrow.lines[1], acquire(1, 120, sensor(777, 10)));
  assert.deepEqual(changeSensor(narrow, 777, 50), scan);
});

test("the laser sweeps across its specified wavelength range at uniform k intervals", () => {
  for (const span of [60, 80, 100, 110, 120]) {
    const { wavelengths } = sweptSource(span);
    assert.equal(wavelengths.length, 1024);
    assert.ok(Math.abs(wavelengths[0] - (1050 - span / 2)) < 1e-9);
    assert.ok(Math.abs(wavelengths.at(-1) - (1050 + span / 2)) < 1e-9);
    const step = 1 / wavelengths[0] - 1 / wavelengths[1];
    for (let i = 1; i < wavelengths.length; i++) {
      assert.ok(Math.abs(1 / wavelengths[i - 1] - 1 / wavelengths[i] - step) < 1e-15);
    }
  }
  assert.throws(() => sweptSource(0), RangeError);
});

test("balanced detection cancels the shared background and retains complementary fringes", () => {
  const laser = sweptSource();
  const re = new Float64Array(maxPixels), im = re.slice();
  const dark = balancedSweep({ re, im }, 0, 42, laser);
  assert.ok(dark.a[512] > .45);
  assert.deepEqual(dark.a, dark.b);
  assert.ok(dark.raw.every(v => v === 0));
  re[230] = .02;
  const line = balancedSweep({ re, im }, 0, 42, laser);
  assert.ok(line.raw.some(v => v > .02) && line.raw.some(v => v < -.02));
  assert.ok(line.raw.every((v, i) => v === Math.fround(line.a[i] - line.b[i])));
  assert.equal(line.depth.indexOf(Math.max(...line.depth)), 230);
});

test("swept-source calibration retains known reflector depths when the span changes", () => {
  for (const span of [60, 100, 120]) {
    const laser = sweptSource(span);
    for (const um of [62, 340, 725]) {
      const current = laser.wavelengths.map((nm, i) =>
        .04 * laser.power[i] * Math.cos(4 * Math.PI * 1.38 * um * 1000 / nm));
      const depth = sweptDepth(current, laser);
      assert.ok(Math.abs(depth.indexOf(Math.max(...depth)) * depthStep - um) < depthStep);
    }
  }
});

test("sweep reconstruction keeps scan position, rates and volume slice coordinates", () => {
  const scan = newScan(100, sweptSource(), volumeSlices);
  advance(scan, 320, 100, 16);
  assert.deepEqual(lineAt(scan, columns), acquire(0, 100, scan.camera, -1.75));
  const narrower = changeSensor(scan, undefined, 60);
  assert.equal(narrower.position, scan.position);
  assert.notDeepEqual(scan.lines[columns].depth, narrower.lines[columns].depth);
  assert.deepEqual(lineAt(narrower, columns), acquire(0, 100, sweptSource(60), -1.75));
});
