import test from "node:test";
import assert from "node:assert/strict";
import { TWO_PI, fft2d, ifft2d, paint, reconstruct } from "../src/pages/slm/optics.js";
import { createMask } from "../src/pages/slm/presets.js";
import { patterns } from "../src/pages/slm/patterns.js";

test("2D FFT and inverse preserve a complex field", () => {
  const n = 16;
  const re = Float32Array.from({ length: n * n }, (_, i) => Math.cos(i));
  const im = Float32Array.from({ length: n * n }, (_, i) => Math.sin(i));
  const buffers = [re, im, n, new Float32Array(n), new Float32Array(n)];
  fft2d(...buffers);
  ifft2d(...buffers);
  for (let i = 0; i < n * n; i++) {
    assert.ok(Math.abs(re[i] - Math.cos(i)) < 1e-5);
    assert.ok(Math.abs(im[i] - Math.sin(i)) < 1e-5);
  }
});

test("each preset produces a wrapped mask and conserves power", () => {
  assert.equal(new Set(patterns.map(([id]) => id)).size, 21);
  for (const [id] of patterns) {
    const mask = createMask(id, 64);
    assert.ok(mask.every(v => v >= 0 && v <= TWO_PI + 1e-6), id);
    const field = reconstruct(mask, 64);
    const total = field.power.reduce((sum, v) => sum + v, 0);
    assert.ok(Math.abs(total - 1) < 1e-5, id);
    assert.ok(field.peak > 0 && field.peak <= 1, id);
  }
});

test("the zero order is centred and phase ramps shift by 16 bins", () => {
  for (const [id, x, y] of [["clear", 32, 32], ["blazed-x", 48, 32], ["blazed-y", 32, 48]]) {
    const { power } = reconstruct(createMask(id, 64), 64);
    assert.ok(power[y * 64 + x] > .99999, id);
  }
});

test("multispot masks keep distinct diffraction orders at every resolution", () => {
  for (const size of [64, 128, 256, 512]) {
    for (const [id, half, spacing] of [["multispot", 2, 32], ["multispot7", 3, 24]]) {
      const { power } = reconstruct(createMask(id, size), size);
      const step = Math.min(spacing, Math.floor((size - 1) / (2 * half)));
      for (let i = -half; i <= half; i++) {
        for (let j = -half; j <= half; j++) {
          assert.ok(power[(size / 2 + i * step) * size + size / 2 + j * step] > .0001, id);
        }
      }
    }
  }
});

test("overlapping samples add phase only once per stroke and wrap at 2π", () => {
  const mask = new Float32Array(64).fill(1.5 * Math.PI);
  const a = { x: 0, y: 0 }, b = { x: 7, y: 7 };
  const stroke = { start: a, radius: 1, base: mask.slice(), mode: "add", angle: Math.PI };
  paint(mask, 8, stroke, b);
  paint(mask, 8, stroke, a);
  for (let i = 0; i < 8; i++) assert.ok(Math.abs(mask[i * 9] - Math.PI / 2) < 1e-6);
  assert.equal(mask[7], stroke.base[7]);
  paint(mask, 8, { ...stroke, mode: "erase" }, a);
  assert.equal(mask[0], 0);
  paint(mask, 8, { ...stroke, mode: "set", angle: 2 }, a);
  assert.equal(mask[0], 2);
});
