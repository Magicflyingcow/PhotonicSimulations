// PET stores the normal angle modulo π. The signed offset must be measured
// against that same normal, so opposite sides occupy opposite detector bins.
export function lineCoordinates(a, b) {
  const normal = Math.atan2(b.y - a.y, b.x - a.x) + Math.PI / 2;
  const angle = (normal + Math.PI) % Math.PI;
  return { angle, offset: a.x * Math.cos(angle) + a.y * Math.sin(angle) };
}

// Add one filtered parallel projection. Keeping signed sums until display
// allows later views to cancel negative contributions from earlier views.
export function backproject(sum, size, center, span, row, theta) {
  const scale = row.length / span;
  const c = Math.cos(theta) * scale;
  const s = Math.sin(theta) * scale;
  for (let y = 0; y < size; y++) {
    const offset = (y - center) * s + (row.length - 1) / 2;
    for (let x = 0; x < size; x++) {
      const u = (x - center) * c + offset;
      if (u < 0 || u >= row.length - 1) continue;
      const k = Math.floor(u);
      sum[y * size + x] += row[k] + (row[k + 1] - row[k]) * (u - k);
    }
  }
}
