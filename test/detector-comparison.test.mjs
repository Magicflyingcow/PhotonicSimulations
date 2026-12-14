import test from "node:test";
import assert from "node:assert/strict";
import { detectors, bins, fraction, measure, recordFlash } from "../public/assay-model.js";
import "../public/scan-model.js";

const options = { photons: 5000, blank: 100, background: 50, first: 0, end: bins, diameter: 2 };
const [pmt, ultra, small, large, sipm] = detectors;

test("flash photons are conserved across gates and peak in the reported interval", () => {
  const profile = Array.from({length: bins}, (_, i) => fraction(i, i + 1));
  const peak = (profile.indexOf(Math.max(...profile)) + .5) * .02;
  assert.ok(peak >= .15 && peak <= .25);
  assert.ok(Math.abs(profile.reduce((a,b) => a+b) - 1) < 1e-12);
  assert.ok(fraction(0, 50) > fraction(50, 100));
  assert.equal(fraction(0, 50) + fraction(50, 100), 1);
});

test("count sensitivities in counts per second per pW convert to probabilities", () => {
  assert.ok(Math.abs(pmt.pde - .2097) < .0002);
  assert.ok(Math.abs(ultra.pde - .2610) < .0002);
});

test("area reduces both optical terms but leaves dark counts unchanged", () => {
  const shared = measure(small, options);
  const matched = measure(small, {...options, diameter: 0});
  assert.equal(measure(large, options).capture, 4 * shared.capture);
  assert.ok(Math.abs(shared.net * 1600 - matched.net) < 1e-10);
  assert.ok(Math.abs(shared.optical * 1600 - matched.optical) < 1e-10);
  assert.equal(shared.dark, matched.dark);
  assert.equal(measure(sipm, options).capture, 1);
  assert.equal(measure(sipm, options).dark, 1e6);
});

test("the matched blank adds its shot noise and changing collection can reverse the ranking", () => {
  const opt = {...options, end: 50};
  const {net, optical, dark, snr} = measure(pmt, opt);
  assert.equal(dark, 50);
  assert.equal(snr, net / Math.sqrt(net + 2 * (optical + dark)));
  const best = diameter => detectors.map(d => measure(d, {...opt, diameter})).sort((a,b) => b.snr - a.snr)[0].detector;
  assert.equal(best(2), ultra);
  assert.equal(best(0), small);
  assert.equal(measure(ultra, {...opt, photons: 0}).snr, 0);
});

test("binned sample-minus-blank expectations agree with the analytic read window", () => {
  const opt = {...options, first: 8, end: 41};
  for (const d of detectors) {
    const trace = recordFlash(d, opt, () => .5);
    const expected = trace.slice(opt.first, opt.end).reduce((n,b) => n + b.expected, 0);
    assert.ok(Math.abs(measure(d, opt).net - expected) < 1e-10);
    assert.ok(trace.every(b => b.observed === b.sample - b.blank));
  }
});

test("scanning returns seven repeatable detector images with transferable results", () => {
  const target = Float32Array.from({length: 64 * 64}, (_, i) => (i % 64) / 63);
  const scan = () => globalThis.ScanModel.simulate(target, 64, 64, {seed: 42});
  const results = structuredClone(scan());
  assert.equal(results.length, 7);
  const score = globalThis.ImageQuality.createMsSsim(target, 64, 64);
  assert.equal(score(target), 1);
  assert.ok(results.every(r => Number.isFinite(score(r.image))));
  assert.deepEqual(results.map(r => r.image), scan().map(r => r.image));
});
