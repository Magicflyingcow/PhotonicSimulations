import React, { useEffect, useRef, useState } from "react";
import { sweepSamples } from "./model";

const last = sweepSamples - 1;
const signed = value => (value > 0 ? "+" : "") + value.toFixed(3);

export function SweepControl({ laser, line, cursor, setCursor, playing, setPlaying }) {
  // The illustrative sweep is deliberately slower than the B-scan clock.
  // Each displayed value comes from the currently selected A-scan.
  const phase = useRef(cursor);
  useEffect(() => {
    if (!playing) phase.current = cursor;
  }, [cursor, playing]);
  useEffect(() => {
    if (!playing) return;
    let frame, time = performance.now();
    function tick(now) {
      if (now - time >= 33) {
        phase.current = (phase.current + (now - time) * sweepSamples / 4000) % sweepSamples;
        time = now;
        setCursor(Math.floor(phase.current));
      }
      frame = requestAnimationFrame(tick);
    }
    frame = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(frame);
  }, [playing, setCursor]);

  return (
    <div className="oct-sensor oct-sweep">
      <div className="ftir-row">
        <span>Sweep detail</span>
        <button className="oct-detail" onClick={() => setPlaying(!playing)}>
          {playing ? "Pause sweep" : "Play sweep"}
        </button>
      </div>
      <label className="ftir-range" style={{ "--progress": cursor / last * 100 + "%" }}>
        <span className="oct-number">{laser.wavelengths[cursor].toFixed(2)} nm</span>
        <span className="ftir-value">{(cursor / last * 1000 / line.rate).toFixed(2)} µs</span>
        <input type="range" min="0" max={last} aria-label="Laser sweep sample" value={cursor}
          aria-valuetext={`Sample ${cursor + 1}, ${laser.wavelengths[cursor].toFixed(2)} nm`}
          onPointerDown={() => setPlaying(false)}
          onChange={e => { setPlaying(false); setCursor(e.target.valueAsNumber); }} />
      </label>
      <div className="ftir-row oct-readings">
        <span>A {line.a[cursor].toFixed(3)}</span>
        <span>B {line.b[cursor].toFixed(3)}</span>
        <span>A − B {signed(line.raw[cursor])}</span>
      </div>
    </div>
  );
}

export function SweepPlot({ line, cursor, inspectSample }) {
  const canvas = useRef(null);
  const [pair, setPair] = useState(false);
  const [zoom, setZoom] = useState(false);
  const start = zoom ? 448 : 0, end = last - start;
  const top = pair ? .8 : .3, bottom = pair ? 0 : -.3;
  const duration = 1000 / line.rate;

  useEffect(() => {
    const { width, height } = canvas.current;
    const ctx = canvas.current.getContext("2d");
    ctx.clearRect(0, 0, width, height);
    function plot(values, colour) {
      ctx.beginPath();
      for (let i = start; i <= end; i++) {
        ctx.lineTo(width * (i - start) / (end - start), height * (top - values[i]) / (top - bottom));
      }
      ctx.strokeStyle = colour;
      ctx.lineWidth = 2.5;
      ctx.stroke();
    }
    if (pair) {
      plot(line.a, "#007e84");
      plot(line.b, "#b02a56");
    } else {
      plot(line.raw, "#414a9b");
    }
  }, [line, pair, start, end, top, bottom]);

  function pick(event) {
    const bounds = event.currentTarget.getBoundingClientRect();
    const u = Math.min(1, Math.max(0, (event.clientX - bounds.left) / bounds.width));
    inspectSample(Math.round(start + u * (end - start)));
  }
  return (
    <section className="ftir-panel oct-chart">
      <div className="oct-heading ftir-row">
        <h2>Balanced signal</h2>
        <div className="oct-switch" role="group" aria-label="Detector signal">
          <button aria-pressed={!pair} onClick={() => setPair(false)}>A − B</button>
          <button aria-pressed={pair} onClick={() => setPair(true)}>Diodes</button>
        </div>
      </div>
      <p className="oct-legend">
        {pair ? <span className="oct-readings"><span>Diode A</span> · <span>Diode B</span></span> : "Difference current (a.u.)"}
        <button aria-pressed={zoom} onClick={() => setZoom(!zoom)}>{zoom ? "Full sweep" : "Zoom fringes"}</button>
      </p>
      <div className="oct-trace">
        <canvas ref={canvas} width="1100" height="280" onPointerDown={pick}
          onPointerMove={e => { if (e.buttons) pick(e); }}
          aria-label={pair ? "Complementary photodiode currents over one sweep" : "Balanced photocurrent over one sweep"} />
        {[0, 1, 2, 3, 4].map(i => (
          <span key={i} className="oct-x" style={{ left: i * 25 + "%" }}>
            {(duration * (start + (end - start) * i / 4) / last).toFixed(zoom ? 2 : 1)}
          </span>
        ))}
        {[top, (top + bottom) / 2, bottom].map((value, i) => (
          <span key={i} className="oct-y" style={{ top: i * 50 + "%" }}>{value.toFixed(1)}</span>
        ))}
        {cursor >= start && cursor <= end && (
          <span className="oct-probe" style={{ left: (cursor - start) / (end - start) * 100 + "%" }} />
        )}
        <span className="oct-distance">Sweep time (µs)</span>
      </div>
    </section>
  );
}
