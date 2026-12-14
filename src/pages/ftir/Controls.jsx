import React, { useState } from "react";
import { ABSORPTION_MEDIA, SENSOR_MAX_NM, SENSOR_MIN_NM } from "./model";

function Range({ label, value, onChange, min, max, step = 1, digits = 0, unit = "", scale = 1 }) {
  const display = (value * scale).toFixed(digits) + unit;
  return (
    <label className="ftir-range">
      <span>{label}</span>
      <span className="ftir-value">{display}</span>
      <input type="range" aria-label={label} aria-valuetext={display} min={min} max={max} step={step}
        value={value} onChange={event => onChange(event.target.valueAsNumber)}
        style={{ "--progress": `${100 * (value - min) / (max - min)}%` }} />
    </label>
  );
}

function Sources({ sources, change }) {
  const [active, setActive] = useState("Halogen");
  const field = key => ({ value: sources[key], onChange: value => change(key, value) });
  return (
    <div className="ftir-sources">
      {["Halogen", "Laser", "Xenon arc"].map((name, i) => {
        const key = ["halogenMag", "laserMag", "xenonMag"][i];
        return (
          <div key={name}>
            <button type="button" aria-expanded={active === name} onClick={() => setActive(active === name ? null : name)}>
              {name}
              <span>{sources[key].toFixed(2)} ×</span>
              <svg aria-hidden="true" width="16" height="16" viewBox="0 0 16 16">
                <path d="m3 6 5 5 5-5" fill="none" stroke="currentColor" strokeWidth="1.5" />
              </svg>
            </button>
            {active === name && (
              <div className="ftir-fields">
                <Range label={`${name} magnitude`} {...field(key)} min={0} max={2} step={.01} digits={2} />
                {name === "Halogen" && <Range label="Temperature" {...field("halogenTempK")} min={2400} max={3600} step={25} unit=" K" />}
                {name === "Laser" && <>
                  <Range label="Laser wavelength" {...field("laserNm")} min={SENSOR_MIN_NM} max={SENSOR_MAX_NM} step={.1} digits={1} unit=" nm" />
                  <Range label="Laser width" {...field("laserWidth")} min={.5} max={20} step={.5} digits={1} unit=" nm" />
                </>}
                {name === "Xenon arc" && <>
                  <Range label="Ripple" {...field("xenonRipplePct")} min={0} max={.2} step={.01} scale={100} unit="%" />
                  <Range label="Ripple period" {...field("xenonPeriodNm")} min={5} max={80} unit=" nm" />
                </>}
              </div>
            )}
          </div>
        );
      })}
      <p>Mix sources by adjusting their magnitudes. Set a source to zero to turn it off.</p>
    </div>
  );
}

export default function Controls({ settings, setSettings }) {
  const [tab, setTab] = useState("Scan controls");
  const change = (key, value) => setSettings(prev => ({ ...prev, [key]: value }));
  const field = key => ({ value: settings[key], onChange: value => change(key, value) });
  const changeSource = (key, value) => change("sources", { ...settings.sources, [key]: value });
  const media = settings.sources.absorptionMedia;

  return (
    <section className="ftir-controls ftir-panel" aria-label="Instrument settings">
      <div className="ftir-tabs" role="group" aria-label="Settings">
        {["Scan controls", "Sources", "Media"].map(name => (
          <button key={name} type="button" aria-pressed={tab === name} onClick={() => setTab(name)}>{name}</button>
        ))}
      </div>
      {tab === "Scan controls" && (
        <>
          <div className="ftir-fields">
            <Range label="Mirror amplitude" {...field("amplitude")} min={10} max={200} unit=" µm" />
            <Range label="Drive frequency" {...field("frequency")} min={0} max={5} step={.1} digits={1} unit=" Hz" />
            <Range label="Samples per scan" {...field("samples")} min={256} max={4096} step={256} />
            <Range label="Noise level" {...field("noise")} min={0} max={.1} step={.0005} digits={4} />
            <Range label="Averaging" {...field("averages")} min={1} max={32} unit=" ×" />
          </div>
          <details className="ftir-advanced">
            <summary>FFT settings</summary>
            <label>
              <input type="checkbox" checked={settings.apodize} onChange={e => change("apodize", e.target.checked)} />
              Hann apodization
            </label>
            <div role="group" aria-label="Zero-fill factor">
              Zero-fill
              {[1, 2, 4].map(n => (
                <button type="button" key={n} aria-pressed={settings.zeroFillFactor === n}
                  onClick={() => change("zeroFillFactor", n)}>{n}×</button>
              ))}
            </div>
          </details>
        </>
      )}
      {tab === "Sources" && <Sources sources={settings.sources} change={changeSource} />}
      {tab === "Media" && (
        <div className="ftir-media">
          <p>Combine absorption bands or leave the path clear.</p>
          {ABSORPTION_MEDIA.map(({ id, label, description }) => (
            <label key={id}>
              <input type="checkbox" checked={media.includes(id)} onChange={event =>
                changeSource("absorptionMedia", event.target.checked ? [...media, id] : media.filter(m => m !== id))
              } />
              <span>{label}<small>{description}</small></span>
            </label>
          ))}
        </div>
      )}
    </section>
  );
}
