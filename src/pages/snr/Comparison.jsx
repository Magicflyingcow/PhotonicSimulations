import React, { useMemo, useState } from "react";
import { Parameters } from "./Controls";
import { Chart, Legend, format } from "./Chart";
import { compare, maxPhotons } from "./model";

const palette = ["#554479", "#ac4226", "#146b60"];
const samples = 321;

export default function Comparison({ choices, setChoices }) {
  const [index, setIndex] = useState(null);
  const [full, setFull] = useState(false);
  const [hidden, setHidden] = useState([]);
  const upper = full ? maxPhotons : Math.min(maxPhotons, Math.max(100, ...choices.map(c => c.photons * 2)));
  const lower = full ? 10 : Math.min(upper / 100, ...choices.map(c => Math.max(1, c.photons / 10)));
  const photonAt = fraction => lower * (upper / lower) ** fraction;
  const series = useMemo(() => choices.map((choice, i) => ({
    label: String.fromCharCode(65 + i),
    color: palette[i],
    mark: choice.photons >= lower ? {
      position: Math.log(choice.photons / lower) / Math.log(upper / lower),
      value: compare(choice).snr,
    } : null,
    values: Array.from({ length: samples }, (_, j) =>
      compare({ ...choice, photons: lower * (upper / lower) ** (j / (samples - 1)) }).snr),
  })), [upper, lower, choices]);
  const visible = useMemo(() => series.filter(line => !hidden.includes(line.label)), [series, hidden]);
  return (
    <>
      <div className="snr-cards">
        {choices.map((settings, i) => {
          const result = compare(settings);
          const change = patch => setChoices(current =>
            current.map((c, k) => k === i ? { ...c, ...patch } : c));
          return (
            <section className="ftir-panel snr-card" key={i} style={{ "--series": palette[i] }}
              aria-label={`Detector ${series[i].label}`}>
              <div className="ftir-row">
                <h2>Detector {series[i].label}</h2>
                <strong>SNR {result.snr.toFixed(3)}</strong>
              </div>
              <Parameters {...{ settings, change }} comparison />
              <div className="ftir-row snr-detected">Detected signal <b>{format(result.signal)}</b></div>
            </section>
          );
        })}
      </div>
      <section className="ftir-panel snr-paper snr-compare">
        <div className="ftir-row">
          <h2>SNR vs signal</h2>
          <Legend {...{ series, hidden, setHidden }} />
          <label><input type="checkbox" checked={full} onChange={e => setFull(e.target.checked)} />Full range</label>
        </div>
        <Chart title="Expected SNR" series={visible} comparison start={0} end={samples} {...{ index, setIndex }}
          pointLabel={i => format(photonAt(i / (samples - 1))) + " photons"}
          xLabel={f => Math.round(photonAt(f)).toLocaleString("en-US", { notation: "compact", maximumSignificantDigits: 3 })} />
        <p className="snr-axis">Incident photons over 1 s · log scale</p>
      </section>
      <p className="snr-hint">Comparison uses detected background counts and assumes no saturation. Each curve sweeps the same input range.</p>
    </>
  );
}
