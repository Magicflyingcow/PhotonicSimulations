import React, { useEffect, useRef, useState } from "react";
import { SweepPlot } from "./Sweep";
import { columns, depthLimit, depthStep, lateralMm, maxNm, minNm, rows, spectralPitch, wavelength } from "./model";

export function palette(heat) {
  const stops = heat
    ? [[3, 8, 21], [37, 53, 119], [0, 151, 172], [236, 204, 74], [255, 246, 219]]
    : [[4, 9, 14], [252, 254, 255]];
  return Array.from({ length: 256 }, (_, i) => {
    const p = i / 255 * (stops.length - 1);
    const j = Math.min(stops.length - 2, Math.floor(p));
    return stops[j].map((v, k) => v + (stops[j + 1][k] - v) * (p - j));
  });
}

function DepthMask({ size, vertical = false }) {
  const limit = depthLimit(size);
  if (limit >= 800) return null;
  return (
    <span className="oct-depth-mask" style={{ [vertical ? "top" : "left"]: limit / 8 + "%" }}>
      {vertical && limit < 600 && "Beyond depth limit"}
    </span>
  );
}

export function BScan({ scan, count, selected, inspect, offset, heat, setHeat }) {
  const limit = scan.camera.swept ? 800 : depthLimit(scan.camera.size);
  const canvas = useRef(null);
  const painted = useRef({});
  useEffect(() => {
    const ctx = canvas.current.getContext("2d");
    if (painted.current.scan !== scan || painted.current.heat !== heat || painted.current.offset !== offset) {
      ctx.clearRect(0, 0, columns, rows);
      painted.current = { scan, offset, heat, colours: palette(heat), end: 0 };
    }
    const { end, colours } = painted.current;
    if (count <= end) return;
    // Write every acquired column, even when a frame spans several A-scans.
    const image = ctx.createImageData(count - end, rows);
    for (let x = end; x < count; x++) {
      const { depth } = scan.lines[offset + x];
      for (let y = 0; y < depth.length; y++) {
        const value = Math.round((depth[y] + 80) / 35 * 255);
        const rgb = colours[Math.max(0, Math.min(255, value))];
        const i = 4 * (y * image.width + x - end);
        image.data[i] = rgb[0];
        image.data[i + 1] = rgb[1];
        image.data[i + 2] = rgb[2];
        image.data[i + 3] = 255;
      }
    }
    ctx.putImageData(image, end, 0);
    painted.current.end = count;
  }, [scan, count, heat, offset]);

  function pick(event) {
    const bounds = event.currentTarget.getBoundingClientRect();
    const column = Math.floor((event.clientX - bounds.left) / bounds.width * columns);
    inspect(Math.max(0, Math.min(count - 1, column)));
  }

  return (
    <>
      <div className="oct-heading ftir-row">
        <h2>Retinal B-scan</h2>
        <div className="oct-switch" role="group" aria-label="B-scan colours">
          <button aria-pressed={!heat} onClick={() => setHeat(false)}>Grey</button>
          <button aria-pressed={heat} onClick={() => setHeat(true)}>Colour</button>
        </div>
      </div>
      <div className="oct-image">
        <div className="oct-image-inner">
          <canvas ref={canvas} width={columns} height={rows}
            aria-label="Synthetic retinal cross-section. Select an acquired A-scan to inspect it."
            role="slider" tabIndex={0} aria-valuemin={1} aria-valuemax={count} aria-valuenow={selected + 1}
            aria-valuetext={`A-scan ${selected + 1}, ${lateralMm(selected).toFixed(2)} mm`}
            onPointerDown={e => { e.currentTarget.setPointerCapture(e.pointerId); pick(e); }}
            onPointerMove={e => { if (e.currentTarget.hasPointerCapture(e.pointerId)) pick(e); }}
            onKeyDown={e => {
              const keys = { Home: 0, End: count - 1, ArrowLeft: selected - 1, ArrowRight: selected + 1 };
              if (Object.hasOwn(keys, e.key)) {
                e.preventDefault();
                inspect(Math.max(0, Math.min(count - 1, keys[e.key])));
              }
            }} />
          {!scan.camera.swept && <DepthMask size={scan.camera.size} vertical />}
          <div className="oct-marker" style={{
            left: (selected + .5) / columns * 100 + "%",
            height: Math.min(100, limit / 8) + "%",
          }} />
          {[0, 200, 400, 600, 800].map(d => <span key={d} className="oct-y" style={{ top: d / 8 + "%" }}>{d}</span>)}
          {[-3, -2, -1, 0, 1, 2, 3].map(x => <span key={x} className="oct-x" style={{ left: (x + 3) / 6 * 100 + "%" }}>{x}</span>)}
          <span className="oct-depth">Depth (µm)</span>
          <span className="oct-distance">Position (mm)</span>
        </div>
      </div>
      <div className="oct-progress ftir-row">
        <span>A-scan {selected + 1} <span>/ {columns}</span></span>
        <span>{lateralMm(selected).toFixed(2)} mm</span>
        <progress value={count} max={columns} aria-label="B-scan acquired" />
      </div>
    </>
  );
}

function Trace({ line, reference, detail, pixel, setPixel }) {
  const spectrum = Boolean(reference);
  const pixels = line.raw.length;
  const canvas = useRef(null);
  const low = detail ? 842 : minNm, high = detail ? 858 : maxNm;
  const start = spectrum ? Math.floor((low - minNm) / spectralPitch(pixels)) : 0;
  const end = spectrum ? pixels - 1 - start : line.depth.length - 1;
  const labels = spectrum ? [low, (low + 850) / 2, 850, (850 + high) / 2, high] : [0, 200, 400, 600, 800];
  const bottom = spectrum ? (detail ? .6 : 0) : -90;
  const top = spectrum ? 1.4 : -30;

  useEffect(() => {
    const { width, height } = canvas.current;
    const ctx = canvas.current.getContext("2d");
    ctx.clearRect(0, 0, width, height);
    function plot(values, colour, dashed) {
      ctx.beginPath();
      for (let i = start; i <= end; i++) {
        const x = spectrum ? (wavelength(i, pixels) - low) / (high - low) : i * depthStep / 800;
        ctx.lineTo(width * x, (top - values[i]) / (top - bottom) * height);
      }
      ctx.setLineDash(dashed ? [10, 8] : []);
      ctx.strokeStyle = colour;
      ctx.lineWidth = dashed ? 2 : 2.6;
      ctx.stroke();
    }
    plot(spectrum ? line.raw : line.depth, spectrum ? "#aa2c59" : "#006e78", false);
    if (spectrum) plot(reference, "#38445b", true);
  }, [line, reference, spectrum, start, end, bottom, top, pixels, low, high]);

  function probe(event) {
    const rect = event.currentTarget.getBoundingClientRect();
    const fraction = Math.min(1, Math.max(0, (event.clientX - rect.left) / rect.width));
    setPixel(Math.min(end, Math.floor((low - minNm + fraction * (high - low)) / spectralPitch(pixels))));
  }
  return (
    <div className="oct-trace">
      <canvas width="1100" height="280" ref={canvas}
        aria-label={spectrum ? "Line sensor signal versus wavelength" : "Reflected amplitude in decibels versus depth"}
        onPointerMove={spectrum ? probe : undefined} onPointerDown={spectrum ? probe : undefined}
        onPointerLeave={spectrum ? () => setPixel(null) : undefined} />
      {!spectrum && !line.a && <DepthMask size={pixels} />}
      {labels.map((label, i) => <span key={i} className="oct-x" style={{ left: i * 25 + "%" }}>{label}</span>)}
      {[top, (top + bottom) / 2, bottom].map((label, i) => (
        <span key={i} className="oct-y" style={{ top: i * 50 + "%" }}>{spectrum ? label.toFixed(1) : label}</span>
      ))}
      {spectrum && pixel !== null && pixel >= start && pixel <= end && (
        <span className="oct-probe" style={{ left: Math.max(0, Math.min(1, (wavelength(pixel, pixels) - low) / (high - low))) * 100 + "%" }}>
          <span data-right={pixel > pixels / 2}>Pixel {pixel + 1} · {wavelength(pixel, pixels).toFixed(2)} nm</span>
        </span>
      )}
      <span className="oct-distance">{spectrum ? "Wavelength (nm)" : "Depth (µm)"}</span>
    </div>
  );
}

export function Signals({ line, reference, selected, pixel, setPixel, cursor, inspectSample }) {
  const [detail, setDetail] = useState(false);
  return (
    <>
      {line.a ? <SweepPlot line={line} cursor={cursor} inspectSample={inspectSample} /> : (
        <section className="ftir-panel oct-chart">
          <div className="oct-heading ftir-row">
            <h2>Sensor spectrum</h2>
            <button className="oct-detail" aria-pressed={detail} onClick={() => setDetail(!detail)}>
              {detail ? "Full spectrum" : "Zoom fringes"}
            </button>
          </div>
          <p>Relative intensity <span className="oct-envelope">SLD envelope</span></p>
          <Trace line={line} reference={reference} detail={detail} pixel={pixel} setPixel={setPixel} />
        </section>
      )}
      <section className="ftir-panel oct-chart">
        <div className="oct-heading ftir-row">
          <h2>Depth profile</h2><span className="oct-number">A-scan {selected + 1}</span>
        </div>
        <p>Amplitude (dB) <span>{line.rate} kHz · {(1000 / line.rate).toFixed(1)} µs per line</span></p>
        <Trace line={line} />
      </section>
    </>
  );
}
