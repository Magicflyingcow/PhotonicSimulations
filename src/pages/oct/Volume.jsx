import React, { useEffect, useRef, useState } from "react";
import { columns, rows, sliceMm, spanMm, widthMm } from "./model";
import { palette } from "./Displays";

const initialView = { yaw: 32, tilt: 26 };
const clamp = (v, low, high) => Math.max(low, Math.min(high, v));
const width = 1000, height = 660;
const vertical = 3.1; // Exaggerated depth, as in the cross-section.

// Orthographic projection. X runs along a B-scan, Y advances per
// B-scan and Z points into the retina. Keep the cut face towards the viewer.
function projection({ yaw, tilt }) {
  const a = yaw * Math.PI / 180, b = tilt * Math.PI / 180;
  const c = Math.cos(a), s = Math.sin(a), t = Math.sin(b), u = Math.cos(b);
  const scale = Math.min(
    (width - 120) / (widthMm * c + spanMm * Math.abs(s)),
    (height - 102) / ((widthMm * Math.abs(s) + spanMm * c) * t + vertical * u)
  );
  return (x, y, z) => [
    width / 2 + scale * (x * c - y * s),
    height / 2 + scale * ((x * s + y * c) * t + (z - .5) * vertical * u),
  ];
}

// Store only the measured portion of each slice. Map log amplitude to
// opacity so weak returns leave the tissue behind them visible.
function texture(cache, scan, slice, count) {
  let plane = cache.planes[slice];
  if (!plane) {
    const canvas = document.createElement("canvas");
    canvas.width = columns;
    canvas.height = rows;
    plane = cache.planes[slice] = { canvas, end: 0 };
  }
  const end = Math.min(columns, count - slice * columns);
  if (end <= plane.end) return plane.canvas;
  const ctx = plane.canvas.getContext("2d");
  const image = ctx.createImageData(end - plane.end, rows);
  for (let x = plane.end; x < end; x++) {
    const values = scan.lines[slice * columns + x].depth;
    // Fill narrow gaps between strong returns along the depth axis. This
    // keeps speckle holes from exposing every slice behind the cut face.
    let opacity = 0;
    for (let z = 0; z < values.length; z++) {
      const v = clamp((values[z] + 80) / 35, 0, 1);
      const rgb = cache.colours[Math.round(255 * v)];
      const i = 4 * (z * image.width + x - plane.end);
      image.data[i] = rgb[0];
      image.data[i + 1] = rgb[1];
      image.data[i + 2] = rgb[2];
      opacity = Math.max(opacity * .975, clamp((v - .36) * 3.6, 0, 1));
      image.data[i + 3] = 255 * opacity;
    }
  }
  ctx.putImageData(image, plane.end, 0);
  plane.end = end;
  return plane.canvas;
}

function render(canvas, cache, scan, count, slice, view) {
  const ctx = canvas.getContext("2d");
  const project = projection(view);
  const x = widthMm / 2, y = spanMm / 2;
  const active = sliceMm(slice, scan.slices);
  const a = project(-x, active, 0), b = project(x, active, 0);
  const c = project(-x, active, 1), d = project(x, active, 1);
  function path(points, colour, thickness = 1) {
    ctx.beginPath();
    points.forEach(point => ctx.lineTo(...point));
    ctx.lineWidth = thickness;
    ctx.strokeStyle = colour;
    ctx.stroke();
  }
  ctx.clearRect(0, 0, width, height);
  for (let j = 0; j < scan.slices; j++) {
    const row = sliceMm(j, scan.slices);
    path([project(-x, row, 1), project(x, row, 1)], "#425667");
  }
  for (let i = -x; i <= x; i++) {
    path([project(i, -y, 1), project(i, y, 1)], "#425667");
  }
  // Project the voxel planes back to front, clipping at the selected slice.
  for (let j = 0; j <= slice; j++) {
    const origin = project(-x, sliceMm(j, scan.slices), 0);
    ctx.save();
    ctx.setTransform((b[0] - a[0]) / columns, (b[1] - a[1]) / columns,
      0, (c[1] - a[1]) / rows, origin[0], origin[1]);
    ctx.globalAlpha = j === slice ? 1 : .78;
    ctx.drawImage(texture(cache, scan, j, count), 0, 0);
    ctx.restore();
  }
  path([a, b, d, c, a], "#ffbe6699", 1.8);
  const fraction = Math.min(1, count / columns - slice);
  path([c, [c[0] + fraction * (d[0] - c[0]), c[1] + fraction * (d[1] - c[1])]], "#ffc66b", 4);
  ctx.fillStyle = "#e4eff7";
  ctx.font = "22px sans-serif";
  ctx.textAlign = "center";
  const [xx, xy] = project(0, y, 1);
  const [yx, yy] = project(view.yaw >= 0 ? x : -x, 0, 1);
  ctx.fillText("X · 6 mm", xx, xy + 34);
  ctx.fillText("Y · 4 mm", yx + (view.yaw >= 0 ? 18 : -18), yy + 29);
}

export default function Volume({ scan, count, slice, selectSlice, heat, showOptics }) {
  const canvas = useRef(null);
  const cache = useRef({});
  const drag = useRef(null);
  const [view, setView] = useState(initialView);
  const last = Math.floor((count - 1) / columns);
  useEffect(() => {
    if (cache.current.scan !== scan || cache.current.heat !== heat) {
      cache.current = { scan, heat, planes: [], colours: palette(heat) };
    }
    render(canvas.current, cache.current, scan, count, slice, view);
  }, [scan, count, slice, view, heat]);

  function turn(yaw, tilt) {
    setView({ yaw: clamp(yaw, -72, 72), tilt: clamp(tilt, 5, 65) });
  }
  return (
    <>
      <div className="oct-heading ftir-row">
        <h2>Retinal volume</h2>
        <button className="oct-detail" onClick={showOptics}>Optical path</button>
      </div>
      <div className="oct-volume">
        <canvas width={width} height={height} ref={canvas} tabIndex={0}
          aria-label="Stack of retinal B-scans. Drag or use the arrow keys to rotate."
          onPointerDown={e => {
            e.currentTarget.setPointerCapture(e.pointerId);
            drag.current = { x: e.clientX, y: e.clientY, ...view };
          }}
          onPointerMove={e => {
            if (!drag.current || !e.currentTarget.hasPointerCapture(e.pointerId)) return;
            const { x, y, yaw, tilt } = drag.current;
            turn(yaw + (e.clientX - x) * .4, tilt - (e.clientY - y) * .35);
          }}
          onLostPointerCapture={() => { drag.current = null; }}
          onKeyDown={e => {
            const moves = { ArrowLeft: [-5, 0], ArrowRight: [5, 0], ArrowUp: [0, 5], ArrowDown: [0, -5] };
            if (!Object.hasOwn(moves, e.key)) return;
            e.preventDefault();
            const [dx, dy] = moves[e.key];
            turn(view.yaw + dx, view.tilt + dy);
          }}
        />
        <div className="ftir-row">
          <span>Drag to rotate</span>
          <button onClick={() => setView(initialView)}>Reset view</button>
        </div>
      </div>
      <div className="oct-slices">
        <label className="ftir-range" style={{ "--progress": slice / (scan.slices - 1) * 100 + "%" }}>
          B-scan {slice + 1} / {scan.slices}
          <span className="ftir-value">Y {sliceMm(slice, scan.slices).toFixed(2)} mm</span>
          <input type="range" aria-label="B-scan slice" min="1" max={scan.slices} value={slice + 1}
            aria-valuetext={`Slice ${slice + 1}, ${last + 1} available`}
            onChange={e => selectSlice(Math.min(last, e.target.valueAsNumber - 1))} />
        </label>
      </div>
    </>
  );
}
