import React, { useEffect, useRef, useState } from "react";
import { Link } from "react-router-dom";
import SiteHeader from "./library/SiteHeader";
import Gallery from "./slm/Gallery";
import { patterns } from "./slm/patterns";
import "./ftir/ftir.css";
import { drawMask, drawField, greyStops, intensityStops, phaseStops } from "./slm/display";
import useMask from "./slm/useMask";
import "./slm/slm.css";

function Icon({ path }) {
  return (
    <svg aria-hidden="true" width="17" height="17" viewBox="0 0 24 24" fill="none"
      stroke="currentColor" strokeWidth="1.7" strokeLinecap="round" strokeLinejoin="round">
      <path d={path} />
    </svg>
  );
}

function Scale({ stops, end }) {
  return (
    <div className="slm-scale" aria-hidden="true">
      0<span style={{ background: `linear-gradient(90deg,${stops.join(",")})` }} />{end}
    </div>
  );
}

function Range({ label, value, unit, min, max, step, change, disabled }) {
  return (
    <label className="slm-range ftir-range" style={{ "--progress": (value - min) / (max - min) * 100 + "%" }}>
      <span className="slm-row">{label}<span>{unit}</span></span>
      <input type="range" aria-label={label} aria-valuetext={unit} value={value}
        min={min} max={max} step={step} disabled={disabled} onChange={e => change(e.target.valueAsNumber)} />
    </label>
  );
}

const tools = [
  ["set", "Set", "M3 21l1-5L17 3l4 4L8 20zM14 6l4 4"],
  ["add", "Add", "M4 12h16M12 4v16"],
  ["erase", "Erase", "M8 20l-6-6L14 2l8 8-10 10H8zm-1-11 10 6M12 20h10"],
];

function PhaseEditor({ size, brush, editor, expanded, toggle }) {
  const canvas = useRef(null);
  const pointer = useRef(null);
  const [cursor, setCursor] = useState(null);
  const { view } = editor;
  useEffect(() => {
    if (view.mask) drawMask(canvas.current, view.mask);
  }, [view]);

  function locate(event) {
    const rect = event.currentTarget.getBoundingClientRect();
    const pixel = fraction => Math.max(0, Math.min(size - 1, Math.floor(fraction * size)));
    return { x: pixel((event.clientX - rect.left) / rect.width), y: pixel((event.clientY - rect.top) / rect.height) };
  }

  function keydown(event) {
    const origin = cursor ?? { x: size / 2, y: size / 2 };
    const step = event.shiftKey ? 10 : 1;
    const directions = { ArrowUp: [0, -step], ArrowDown: [0, step], ArrowLeft: [-step, 0], ArrowRight: [step, 0] };
    if (directions[event.key]) {
      const [dx, dy] = directions[event.key];
      const bound = v => Math.max(0, Math.min(size - 1, v));
      setCursor({ x: bound(origin.x + dx), y: bound(origin.y + dy) });
    } else if (event.key === " " || event.key === "Enter") {
      if (!event.repeat) {
        editor.start(origin, brush);
        editor.end();
      }
    } else return;
    event.preventDefault();
  }

  return (
    <section className="slm-pane">
      <div className="slm-row slm-pane-title">
        <h2>Phase mask</h2>
        <span className="slm-hint"><Icon path={tools[0][2]} /> Draw</span>
        <button className="slm-expand" aria-pressed={expanded} onClick={toggle}>
          <Icon path="M3 9V3h6m6 0h6v6m0 6v6h-6m-6 0H3v-6" />
          {expanded ? "Compact" : "Expand"}
        </button>
      </div>
      <div className="slm-square">
        <canvas ref={canvas} width={size} height={size} tabIndex={0} className="slm-mask"
          aria-label="Draw on the phase mask. Move with arrow keys and press Space to paint."
          onFocus={() => setCursor(p => p ?? { x: size / 2, y: size / 2 })}
          onBlur={() => setCursor(null)} onKeyDown={keydown}
          onPointerDown={event => {
            if (event.button !== 0 || pointer.current !== null || !view.mask) return;
            event.currentTarget.setPointerCapture(event.pointerId);
            pointer.current = event.pointerId;
            const p = locate(event);
            setCursor(p);
            editor.start(p, brush);
          }}
          onPointerMove={event => {
            if (pointer.current !== null && pointer.current !== event.pointerId) return;
            const p = locate(event);
            setCursor(p);
            if (pointer.current !== null) editor.move(p);
          }}
          onPointerLeave={() => setCursor(null)}
          onLostPointerCapture={() => {
            editor.end();
            pointer.current = null;
            setCursor(null);
          }} />
        {cursor && <span className="slm-brush" style={{
          left: (cursor.x + .5) / size * 100 + "%", top: (cursor.y + .5) / size * 100 + "%",
          width: (2 * brush.radius + 1) / size * 100 + "%",
        }} />}
      </div>
      <Scale stops={phaseStops} end="2π" />
    </section>
  );
}

function FarField({ field, size, display, update }) {
  const canvas = useRef(null);
  const { zoom, mono } = display;
  const [probe, setProbe] = useState(null);
  const width = size / zoom;
  function inspect(event) {
    const rect = event.currentTarget.getBoundingClientRect();
    const bin = v => Math.min(width - 1, Math.max(0, Math.floor(v * width))) - width / 2;
    setProbe({ x: bin((event.clientX - rect.left) / rect.width), y: bin((event.clientY - rect.top) / rect.height) });
  }
  const value = probe && field && field.power[(probe.y + size / 2) * size + probe.x + size / 2] / field.peak;
  useEffect(() => setProbe(null), [size, zoom]);
  useEffect(() => {
    if (field) drawField(canvas.current, field, size, display);
  }, [field, size, display]);
  return (
    <section className="slm-pane">
      <div className="slm-row slm-pane-title">
        <h2>Far field</h2>
        <div className="slm-zoom">
          <button aria-label="Zoom out" disabled={zoom <= 1} onClick={() => update({ zoom: zoom / 2 })}>−</button>
          <span aria-live="polite">{zoom}×</span>
          <button aria-label="Zoom in" disabled={zoom >= size / 16} onClick={() => update({ zoom: zoom * 2 })}>+</button>
        </div>
      </div>
      <div className="slm-square">
        <canvas ref={canvas} width={width} height={width} onPointerMove={inspect}
          onPointerDown={inspect} onPointerLeave={() => setProbe(null)} hidden={!field}
          aria-label="Reconstructed far-field intensity, relative to the brightest pixel" />
        {probe && field && <span className="slm-probe">
          ({probe.x}, {probe.y}) · {(value * 100).toPrecision(3)}%
        </span>}
        {!field && <span role="status">Computing…</span>}
      </div>
      <Scale stops={mono ? greyStops : intensityStops} end="Peak" />
    </section>
  );
}

function initialZoom(preset, size) {
  const [, , width] = patterns.find(([id]) => id === preset);
  return Math.max(1, size / width);
}

export default function LcosSlmDemo() {
  const [preset, setPreset] = useState("petal");
  const [expanded, setExpanded] = useState(false);
  const [size, setSize] = useState(512);
  const [brush, setBrush] = useState({ mode: "set", radius: 10, angle: Math.PI });
  const [display, setDisplay] = useState({ zoom: initialZoom(preset, size), log: true, gamma: .75, mono: false });
  const editor = useMask(preset, size);
  const { canUndo, canRedo } = editor.view;
  const adjust = changes => setBrush(current => ({ ...current, ...changes }));
  const update = changes => setDisplay(current => ({ ...current, ...changes }));

  function choose(id, resolution = size) {
    if (id === preset && size === resolution) editor.navigate("reset");
    setPreset(id);
    setSize(resolution);
    update({ zoom: initialZoom(id, resolution) });
  }

  return (
    <div className="library slm">
      <div className="library-shell">
        <SiteHeader>
          <Link to="/ftir/fourier-insight"><Icon path="M2 5q5-2 10 1 5-3 10-1v14q-5-2-10 1-5-3-10-1zM12 6v14" />Fourier guide</Link>
        </SiteHeader>
        <main>
          <div className="slm-row slm-title">
            <h1>LCOS-SLM Playground</h1>
            <div className="slm-history">
              <button disabled={!canUndo} onClick={() => editor.navigate("undo")}>
                <Icon path="M9 4 3 10l6 6M3 10h11a7 7 0 0 1 7 7v2" />Undo
              </button>
              <button disabled={!canRedo} onClick={() => editor.navigate("redo")}>
                <Icon path="m15 4 6 6-6 6M21 10H10a7 7 0 0 0-7 7v2" />Redo
              </button>
              <button className="slm-reset" onClick={() => choose(preset)}>
                <Icon path="M3 11a9 9 0 1 1 2 7M3 4v7h7" />Reset preset
              </button>
            </div>
          </div>
          <div className="slm-work">
            <div className="slm-pair" data-expanded={expanded}>
              <PhaseEditor key={preset + size} size={size} brush={brush} editor={editor}
                expanded={expanded} toggle={() => setExpanded(!expanded)} />
              <FarField size={size} field={editor.field} display={display} update={update} />
            </div>
            <aside className="slm-tools" aria-label="SLM controls">
              <div className="slm-selects">
                <label>Preset
                  <select value={preset} onChange={e => choose(e.target.value)}>
                    {patterns.map(([id, label]) => <option key={id} value={id}>{label}</option>)}
                  </select>
                </label>
                <label>Resolution
                  <select value={size} onChange={e => choose(preset, +e.target.value)}>
                    {[64, 128, 256, 512].map(n => <option key={n} value={n}>{n} × {n}</option>)}
                  </select>
                </label>
              </div>
              <section>
                <h2>Brush</h2>
                <div className="slm-segment" role="group" aria-label="Brush mode">
                  {tools.map(([id, label, path]) => (
                    <button key={id} aria-pressed={brush.mode === id} onClick={() => adjust({ mode: id })}>
                      <Icon path={path} />{label}
                    </button>
                  ))}
                </div>
                <Range label="Radius" unit={brush.radius + " px"} value={brush.radius} min={1} max={64} step={1}
                  change={radius => adjust({ radius })} />
                <Range label="Phase" value={brush.angle / Math.PI} unit={Number((brush.angle / Math.PI).toFixed(4)) + "π"}
                  min={0} max={2} step={.0025} disabled={brush.mode === "erase"} change={v => adjust({ angle: v * Math.PI })} />
              </section>
              <section>
                <div className="slm-row">
                  <h2>Intensity</h2>
                  <label className="slm-mono"><input type="checkbox" checked={display.mono}
                    onChange={e => update({ mono: e.target.checked })} />Greyscale</label>
                </div>
                <div className="slm-segment" role="group" aria-label="Intensity scale">
                  {["Log", "Linear"].map(name => (
                    <button key={name} aria-pressed={display.log === (name === "Log")} onClick={() => update({ log: name === "Log" })}>{name}</button>
                  ))}
                </div>
                <Range label="Gamma" unit={display.gamma.toFixed(2)} value={display.gamma} min={.2} max={2} step={.05}
                  change={gamma => update({ gamma })} />
              </section>
            </aside>
          </div>
          <Gallery preset={preset} choose={choose} />
          <details className="slm-guide">
            <summary>How the phase mask shapes the far field</summary>
            <p>Each pixel shifts the phase of a uniform monochromatic wave. The far field shows the squared
              magnitude of the 2D Fourier transform of exp(iφ). Its centre is the zero order.</p>
            <p>Set replaces the phase. Add shifts it once per stroke, wrapping at 2π. Erase returns it to zero.
              Use the arrow keys and Space to paint with the keyboard. Changing preset or resolution starts a new mask.</p>
            <p>Zoom crops the central frequencies. At 1× you see the full field. The probe shows bin offsets from the centre and the percentage of peak intensity. The scale and gamma affect
              brightness only. The ideal model omits pixel gaps, aberrations and stray reflections.</p>
          </details>
        </main>
      </div>
    </div>
  );
}
