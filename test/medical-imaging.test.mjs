import assert from "node:assert/strict";
import test from "node:test";
import { backproject, lineCoordinates } from "../public/projection.js";

test("PET keeps the sign of offsets on opposite sides of the ring", () => {
  for (const x of [-12, 12]) {
    const a = { x, y: -15 }, b = { x, y: 15 };
    for (const [p, q] of [[a, b], [b, a]]) {
      const { angle, offset } = lineCoordinates(p, q);
      assert.equal(angle, 0);
      assert.equal(offset, x);
    }
  }
});

test("reversing a detector pair does not move a PET sinogram coordinate", () => {
  const a = { x: 24, y: 32 }, b = { x: -40, y: 0 };
  const forward = lineCoordinates(a, b), reverse = lineCoordinates(b, a);
  assert.ok(forward.angle >= 0 && forward.angle < Math.PI);
  assert.ok(Math.abs(forward.angle - reverse.angle) < 1e-12);
  assert.ok(Math.abs(forward.offset - reverse.offset) < 1e-12);
});

test("incremental CT and SPECT projections match a full signed sum", () => {
  for (const [size, center, span] of [[16, 7.5, 16], [16, 8, 19.2]]) {
    const sum = new Float32Array(size * size);
    const rows = Array.from({ length: 12 }, (_, a) =>
      Float32Array.from({ length: 20 }, (_, i) => Math.sin(i * a + 1)));
    for (const [a, row] of rows.entries()) {
      backproject(sum, size, center, span, row, a * Math.PI / rows.length);
    }
    for (let i = 0; i < sum.length; i++) {
      const x = i % size - center, y = Math.floor(i / size) - center;
      const expected = rows.reduce((total, row, a) => {
        const theta = a * Math.PI / rows.length;
        const bin = ((x * Math.cos(theta) + y * Math.sin(theta)) / span + .5) * row.length - .5;
        const k = Math.floor(bin), f = bin - k;
        if (k < 0 || k >= row.length - 1) return total;
        return total + row[k] * (1 - f) + row[k + 1] * f;
      }, 0);
      assert.ok(Math.abs(sum[i] - expected) < 1e-5);
    }
  }
});
