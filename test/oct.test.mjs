import assert from "node:assert/strict";
import test from "node:test";
import {
  acquire, advance, columns, depthStep, expose, lateralMm, maxNm, minNm, pixels,
  reconstruct, resolutionUm, retina, rows, source,
} from "../src/pages/oct/model.js";

test("the 2,048-pixel sensor sees a 50 nm FWHM source centred on 850 nm", () => {
  assert.equal(source.length, 2048);
  const spacing = (maxNm - minNm) / (pixels - 1);
  const peak = source.indexOf(Math.max(...source));
  assert.ok(Math.abs(minNm + spacing * peak - 850) < spacing);
  assert.ok(Math.abs(source.filter(v => v >= .5).length * spacing - 50) < spacing);
  assert.ok(Math.abs(resolutionUm - 4.62) < .01);
  assert.ok(reconstruct(source).every(db => db <= -170));
});

test("the round-trip spectral fringes of a reflector reconstruct at its physical depth", () => {
  // Generate a wavelength-domain signal independently of the forward model.
  for (const um of [62, 340, 725]) {
    const signal = source.map((power, i) => {
      const nm = minNm + (maxNm - minNm) * i / (pixels - 1);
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
