import React, { useId, useState } from "react";
import { Icon } from "../ftir/InstrumentHeader";
import { maxDark, maxPhotons, presets } from "./model";

export function Numeric({ label, value, onChange, max, min = 0, step = 1, range = false, log = false, unit = "" }) {
  const id = useId();
  const [draft, setDraft] = useState(null);
  const ratio = log ? Math.log1p(value) / Math.log1p(max) : (value - min) / (max - min);
  const commit = text => {
    if (text !== "" && Number.isFinite(Number(text))) {
      const rounded = Math.round(Number(text) / step) * step;
      onChange(Math.min(max, Math.max(min, Number(rounded.toFixed(2)))));
    }
    setDraft(null);
  };
  return (
    <div className="ftir-range snr-field">
      <label htmlFor={id}>{label}</label>
      <div className="snr-input">
        <input id={id} type="number" value={draft ?? value} min={min} max={max} step={step}
          onChange={event => {
            const input = event.target;
            setDraft(input.value);
            if (input.value && input.validity.valid) onChange(input.valueAsNumber);
          }}
          onBlur={event => commit(event.target.value)}
          onKeyDown={event => { if (event.key === "Enter") event.currentTarget.blur(); }} />
        {unit && <span>{unit}</span>}
      </div>
      {range && <input type="range" aria-label={label} aria-valuetext={value + " " + unit}
        min={log ? 0 : min} max={log ? 1000 : max} step={log ? 1 : step}
        value={log ? Math.round(ratio * 1000) : value}
        style={{ "--progress": `${100 * ratio}%` }}
        onChange={event => {
          const n = event.target.valueAsNumber;
          onChange(log ? Math.round(Math.expm1(n / 1000 * Math.log1p(max))) : n);
        }} />}
    </div>
  );
}

export function Detector({ settings, change }) {
  const match = presets.findIndex(p => p.qe === settings.qe && p.dark === settings.dark && p.model === settings.model);
  return (
    <label className="snr-preset">
      <span>Detector preset</span>
      <select value={match} onChange={event => {
        const { qe, dark, model } = presets[event.target.value];
        change({ qe, dark, model, ...(model === "none" && { saturation: false }) });
      }}>
        {match < 0 && <option value={-1} disabled>Custom · {settings.model === "sipm" ? "SiPM" : settings.model === "none" ? "No saturation" : "PMT"}</option>}
        {presets.map((p, i) => <option value={i} key={p.name}>{p.name}</option>)}
      </select>
    </label>
  );
}

export function Parameters({ settings, change, comparison = false }) {
  const field = key => ({
    value: settings[key], range: !comparison,
    onChange: value => change({ [key]: value }),
  });
  return (
    <>
      <Detector {...{ settings, change }} />
      <Numeric label="Signal photons" max={maxPhotons} {...field("photons")} log />
      <Numeric label="Quantum efficiency" unit="%" max={100} step={.01} {...field("qe")} />
      <Numeric label="Dark counts" max={maxDark} {...field("dark")} log />
      <Numeric label={comparison ? "Background counts" : "Background photons"}
        max={comparison ? maxDark : 5000} {...field("background")} />
    </>
  );
}

export default function Controls({ settings, change, reset, auto, setAuto, subtract, setSubtract, pending, run }) {
  const [sampling, setSampling] = useState(false);
  return (
    <section className="ftir-panel ftir-controls snr-controls" aria-label="Simulation settings">
      <div className="ftir-tabs" role="group" aria-label="Settings">
        <button aria-pressed={!sampling} onClick={() => setSampling(false)}>Detector</button>
        <button aria-pressed={sampling} onClick={() => setSampling(true)}>Sampling</button>
        <button className="snr-reset" onClick={reset}>
          <Icon><path d="M3 11a9 9 0 1 1 2 7M3 4v7h7" /></Icon>Reset
        </button>
      </div>
      {sampling ? (
        <div className="snr-parameters snr-sampling">
          <Numeric label="Time bins" min={50} max={5000} step={50} value={settings.bins}
            onChange={bins => change({ bins })} range />
          <Numeric label="Random seed" max={4294967295} value={settings.seed} onChange={seed => change({ seed })} />
          <label><input type="checkbox" checked={auto} onChange={event => setAuto(event.target.checked)} />Auto-update</label>
          <label><input type="checkbox" checked={settings.saturation} disabled={settings.model === "none"}
            onChange={event => change({ saturation: event.target.checked })} />Apply saturation</label>
          <p>{settings.model === "pmt" ? "PMT model · 10% loss at 6 million counts/s." : settings.model === "sipm"
            ? "SiPM model · 229,296 pixels per bin." : "Saturation is off for the ideal detector."}</p>
          <p>Keep the seed fixed to reproduce a result. New run draws a fresh sample.</p>
        </div>
      ) : (
        <div className="snr-parameters"><Parameters {...{ settings, change }} /></div>
      )}
      <label className="snr-subtract"><input type="checkbox" checked={subtract}
        onChange={event => setSubtract(event.target.checked)} />Subtract expected dark + background</label>
      <div className="snr-run ftir-actions">
        {(!auto || pending) && <button onClick={() => run(false)}>Apply</button>}
        <button className="ftir-play" onClick={() => run(true)}>
          <Icon><path d="M3 6h2c6 0 7 12 13 12h3m-4-4 4 4-4 4M3 18h2q3 0 5-4M14 9q2-3 4-3h3m-4-4 4 4-4 4" /></Icon>New run
        </button>
      </div>
    </section>
  );
}
