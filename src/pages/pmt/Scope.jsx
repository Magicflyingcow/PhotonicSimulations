import React, { useLayoutEffect, useRef, useState } from "react";
import { countRate, sampleRate } from "./model";

const teal = "#155e55";
const clay = "#a5442c";
const divisions = [0, 1, 2, 3, 4];

function scaleFor(peak) {
  const unit = 10 ** Math.floor(Math.log10(peak));
  return unit * [1, 1.5, 2, 3, 4, 5, 6, 8, 10].find(step => unit * step >= peak);
}

function prepare(canvas) {
  const dpr = window.devicePixelRatio || 1;
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  if (canvas.width !== Math.round(width * dpr) || canvas.height !== Math.round(height * dpr)) {
    canvas.width = Math.round(width * dpr);
    canvas.height = Math.round(height * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, width, height);
  ctx.lineJoin = "round";
  ctx.lineWidth = 1.8;
  return { ctx, width, height };
}

function drawAnalog(canvas, state, duration, start, top) {
  const { ctx, width, height } = prepare(canvas);
  const { history, time, tick } = state;
  const baseline = height * .85;
  const line = new Path2D();
  let x, y, first;
  for (let i = start; i < history.length; i++) {
    const t = (tick - (history.length - 1 - i)) / sampleRate;
    x = width * (1 - (time - t) / duration);
    y = baseline - height * .8 * history[i] / top;
    if (i === start) {
      first = x;
      line.moveTo(x, y);
    } else line.lineTo(x, y);
  }
  if (first === undefined) return;
  ctx.strokeStyle = teal;
  ctx.stroke(line);
  const shade = ctx.createLinearGradient(0, 0, 0, baseline);
  shade.addColorStop(0, "#19756474");
  shade.addColorStop(1, "#1975640d");
  line.lineTo(x, baseline);
  line.lineTo(first, baseline);
  ctx.fillStyle = shade;
  ctx.fill(line);
  ctx.beginPath();
  ctx.arc(x, y, 4, 0, Math.PI * 2);
  ctx.fillStyle = teal;
  ctx.fill();
}

function drawLogic(canvas, state, duration) {
  const { ctx, width, height } = prepare(canvas);
  const high = .16 * height;
  const low = .84 * height;
  const px = t => width * (1 - (state.time - t) / duration);
  let end = px(0);
  ctx.beginPath();
  ctx.moveTo(end, low);
  ctx.fillStyle = "#ac472924";
  for (const pulse of state.triggers) {
    if (px(pulse.end) < 0) continue;
    const left = px(pulse.start);
    if (left > end) {
      ctx.lineTo(end, low);
      ctx.lineTo(left, low);
      ctx.lineTo(left, high);
    }
    const right = Math.max(end, px(pulse.end));
    ctx.fillRect(Math.max(left, end), high, right - Math.max(left, end), low - high);
    ctx.lineTo(right, high);
    end = right;
  }
  ctx.lineTo(end, low);
  ctx.lineTo(width, low);
  ctx.strokeStyle = clay;
  ctx.stroke();
}

function Probe({ state, duration }) {
  const [position, setPosition] = useState(null);
  const delay = (1 - (position ?? 1)) * duration;
  const t = state.time - delay;
  const index = state.history.length - 1 - state.tick + Math.round(t * sampleRate);
  const voltage = state.history[Math.min(index, state.history.length - 1)];
  const high = state.triggers.some(p => p.start <= t && p.end > t);
  const reading = voltage == null ? "No sample" : `${voltage.toFixed(3)} V · TTL ${high ? "3.3" : "0"} V`;

  return (
    <div className="pmt-probe" onPointerLeave={() => setPosition(null)}
      onPointerMove={e => {
        const rect = e.currentTarget.getBoundingClientRect();
        setPosition(Math.max(0, Math.min(1, (e.clientX - rect.left) / rect.width)));
      }}>
      <input aria-label="Inspect signal history" aria-valuetext={`${delay.toFixed(3)} seconds ago, ${reading}`}
        type="range" min={0} max={duration * sampleRate} value={Math.round((position ?? 1) * duration * sampleRate)}
        onFocus={() => setPosition(prev => prev ?? 1)} onBlur={() => setPosition(null)}
        onKeyDown={e => { if (e.key === "Escape") setPosition(null); }}
        onChange={e => setPosition(e.target.valueAsNumber / (duration * sampleRate))} />
      {position != null && (
        <div style={{ left: `${position * 100}%` }}>
          <span style={position > .5 ? { right: 5 } : { left: 5 }}>
            −{delay.toFixed(3)} s<br />{reading}
          </span>
        </div>
      )}
    </div>
  );
}

export default function Scope({ state, settings }) {
  const analog = useRef(null);
  const logic = useRef(null);
  const { window: duration, threshold } = settings;
  const start = Math.max(0, state.history.length - Math.round(duration * sampleRate) - 1);
  let peak = 0;
  for (let i = start; i < state.history.length; i++) peak = Math.max(peak, state.history[i]);
  const top = scaleFor(Math.max(.4, peak, settings.noise * 6, threshold * 1.12));
  const [size, setSize] = useState(0);

  useLayoutEffect(() => {
    const observer = new ResizeObserver(() => setSize(n => n + 1));
    observer.observe(analog.current);
    observer.observe(logic.current);
    return () => observer.disconnect();
  }, []);

  useLayoutEffect(() => {
    drawAnalog(analog.current, state, duration, start, top);
    drawLogic(logic.current, state, duration);
  }, [state, duration, start, top, size]);

  return (
    <section className="ftir-panel pmt-scope" aria-label="PMT oscilloscope">
      <div className="pmt-screen">
        <div className="ftir-row pmt-key">
          <span className="ftir-figure">Fig. 02 <span>/</span> Voltage (V)</span>
          <div>
            <span>Analog</span>
            <span>TTL</span>
            <span>Threshold {threshold.toFixed(2)} V</span>
          </div>
        </div>
        <div className="pmt-graphs">
          <div className="pmt-analog">
            {divisions.map(i => (
              <span key={i} className="pmt-volts" style={{ top: `${85 - i * 20}%` }}>
                {Number((i * top / 4).toPrecision(3))}
              </span>
            ))}
            <canvas ref={analog} aria-label="Analog voltage in volts" />
            <div className="pmt-threshold" style={{ top: `${85 - threshold * 80 / top}%` }} />
          </div>
          <div className="pmt-logic">
            <span className="pmt-volts" style={{ top: "16%" }}>3.3</span>
            <span className="pmt-volts" style={{ top: "84%" }}>0</span>
            <canvas ref={logic} aria-label="TTL output in volts" />
          </div>
          <Probe state={state} duration={duration} />
          {divisions.map(i => (
            <span key={i} className="pmt-seconds" style={{ left: `${25 * i}%` }}>
              {i === 4 ? "Now" : `−${Number((duration * (4 - i) / 4).toFixed(3))} s`}
            </span>
          ))}
        </div>
      </div>
      <dl className="ftir-metrics">
        <div><dt>TTL count rate</dt><dd>{countRate(state)} <span>cps</span></dd></div>
        <div><dt>Peak voltage</dt><dd>{peak.toFixed(peak < 100 ? 2 : 0)} <span>V</span></dd></div>
        <div><dt>Total counts</dt><dd>{state.total.toLocaleString("en-US")}</dd></div>
      </dl>
    </section>
  );
}
