import React, { useEffect, useId, useMemo, useRef, useState } from "react";
import { Link } from "react-router-dom";
import Brand from "./library/Brand";
import Field from "./profile/Field";
import { createNoise, speckle } from "./profile/sensor";
import "./library/library.css";
import "./profile/profile.css";

const initialMotion = { xHz: 0.12, yHz: 0.08, xAmount: 12, yAmount: 8 };

function Control({ name, unit, min = 0, max, step = 1, value, onChange }) {
  const id = useId();
  const [draft, setDraft] = useState(null);
  const digits = step === 0.01 ? 2 : step === 0.5 ? 1 : 0;
  const commit = text => {
    if (text !== "") {
      const rounded = Math.round(Number(text) / step) * step;
      onChange(Math.max(min, Math.min(max, Number(rounded.toFixed(digits)))));
    }
    setDraft(null);
  };

  return (
    <div className="ps-control">
      <label htmlFor={id}>{name}</label>
      <div className="ps-number">
        <input type="number" min={min} max={max} step={step} value={draft ?? value.toFixed(digits)}
          aria-label={name + " in " + unit}
          onChange={event => {
            const input = event.target;
            setDraft(input.value);
            if (input.value && input.validity.valid) onChange(input.valueAsNumber);
          }}
          onBlur={event => commit(event.target.value)}
          onKeyDown={event => { if (event.key === "Enter") event.currentTarget.blur(); }} />
        <span>{unit}</span>
      </div>
      <input id={id} type="range" min={min} max={max} step={step} value={value}
        aria-valuetext={`${value} ${unit}`} style={{ "--fill": `${100 * (value - min) / (max - min)}%` }}
        onChange={event => onChange(event.target.valueAsNumber)} />
    </div>
  );
}

function Choice({ name, options, value, onChange }) {
  return (
    <div className="ps-choice" role="group" aria-label={name}>
      {options.map(([key, label]) => (
        <button key={key} aria-pressed={key === value} onClick={() => onChange(key)}>{label}</button>
      ))}
    </div>
  );
}

function MotionAxis({ axis, motion, update }) {
  const hz = axis + "Hz";
  const amount = axis + "Amount";
  return (
    <fieldset className={`ps-axis ps-${axis}`}>
      <legend>{axis.toUpperCase()} axis</legend>
      <Control name="Frequency" unit="Hz" max={2} step={0.01} value={motion[hz]} onChange={v => update(hz, v)} />
      <Control name="Amplitude" unit="%" max={50} value={motion[amount]} onChange={v => update(amount, v)} />
    </fieldset>
  );
}

export default function ProfileSensor() {
  const [noise, setNoise] = useState(createNoise);
  const [sigma, setSigma] = useState(2.5);
  const [size, setSize] = useState(64);
  const [scale, setScale] = useState("fit");
  const [smooth, setSmooth] = useState(true);
  const [bands, setBands] = useState(false);
  const [motion, setMotion] = useState(initialMotion);
  const [playing, setPlaying] = useState(() => !matchMedia("(prefers-reduced-motion: reduce)").matches);
  const position = useRef(null);
  const source = useMemo(() => speckle(noise, sigma), [noise, sigma]);
  const update = (key, value) => setMotion(previous => ({ ...previous, [key]: value }));

  useEffect(() => {
    const media = matchMedia("(prefers-reduced-motion: reduce)");
    const pause = () => { if (media.matches) setPlaying(false); };
    media.addEventListener("change", pause);
    return () => media.removeEventListener("change", pause);
  }, []);

  return (
    <div className="library ps-page">
      <div className="library-shell">
        <header className="library-header">
          <Brand />
          <nav aria-label="Simulator navigation">
            <Link to="/">← Simulation library</Link>
            <Link to="/?live">Live hardware</Link>
          </nav>
        </header>
        <main>
          <div className="ps-title">
            <h1>Profile <em>sensor</em></h1>
            <div className="ps-actions">
              <button onClick={() => setNoise(createNoise())}>
                <svg viewBox="0 0 24 24" aria-hidden="true"><path d="M3 6h2c6 0 7 12 13 12h3m-4-4 4 4-4 4M3 18h2q3 0 5-4M14 9q2-3 4-3h3m-4-4 4 4-4 4"/></svg>
                New speckle
              </button>
              <button className="ps-primary" onClick={() => setPlaying(current => !current)}>
                <svg viewBox="0 0 20 20" aria-hidden="true">
                  <path fill="currentColor" stroke="none" d={playing ? "M4 3h4v14H4zM12 3h4v14h-4z" : "M4 2l13 8-13 8z"} />
                </svg>
                {playing ? "Pause" : "Play"}
              </button>
            </div>
          </div>

          <div className="ps-lab">
            <Field {...{ source, size, smooth, bands, scale, motion, playing, position }} />
            <aside className="ps-settings" aria-label="Simulation controls">
              <section>
                <div className="ps-heading">
                  <h2>Sensor</h2>
                  <Choice name="Resolution" options={[[64, "64 × 64"], [128, "128 × 128"]]} value={size} onChange={setSize} />
                </div>
                <Control name="Grain size σ" min={1} max={8} step={0.5} value={sigma} onChange={setSigma} unit="px" />
                <div className="ps-row">
                  <span>Profiles</span>
                  <Choice name="Profiles" options={[[false, "Traces"], [true, "Bands"]]} value={bands} onChange={setBands} />
                </div>
                <label className="ps-row">Display scale
                  <select value={scale} onChange={event => setScale(event.target.value)}>
                    <option value="fit">Fit to view</option>
                    {Array.from({ length: 10 }, (_, i) => <option key={i} value={i + 3}>{i + 3}×</option>)}
                  </select>
                </label>
                <label className="ps-row">Bilinear sampling
                  <input type="checkbox" role="switch" checked={smooth} onChange={event => setSmooth(event.target.checked)} />
                </label>
              </section>
              <section>
                <div className="ps-heading">
                  <h2>Motion</h2>
                  <button className="ps-reset" onClick={() => setMotion(initialMotion)}>
                    <svg viewBox="0 0 24 24" aria-hidden="true"><path d="M4 11a8 8 0 1 1 2 7M4 5v6h6"/></svg>Reset motion
                  </button>
                </div>
                <div className="ps-motion">
                  <MotionAxis axis="x" motion={motion} update={update} />
                  <MotionAxis axis="y" motion={motion} update={update} />
                </div>
                <div className="ps-note">
                  <svg viewBox="-32 -32 64 64" aria-hidden="true">
                    <circle r="28" strokeDasharray="2 3" />
                    <path d="M-31 0h62M0-31v62" />
                    <g ref={position}><circle r="4" fill="currentColor" /></g>
                  </svg>
                  <p>Amplitude is a percentage of the sensor width or height. Set frequency to zero to stop one axis.</p>
                </div>
              </section>
            </aside>
          </div>
          <details className="ps-explainer">
            <summary>How to read the profiles</summary>
            <p>Each pixel shows simulated laser speckle on a scale of 0 to 1. The X profile adds the pixels in each column. The Y profile adds those in each row. Move the crosshair to compare a pixel with both totals.</p>
            <p>Traces run from zero to each profile’s peak. Bands use the full colour range from each profile’s minimum to its maximum. The numbers below the field show the sums before rescaling.</p>
            <p>Use the arrow keys to select a pixel. Hold Shift while pressing an arrow to pan. Centre resets the pan and returns both oscillations to their starting point.</p>
          </details>
        </main>
      </div>
    </div>
  );
}
