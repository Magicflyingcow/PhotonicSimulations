import React, { useEffect, useState } from "react";
import { Link } from "react-router-dom";
import Range from "../components/InstrumentRange";
import InstrumentHeader, { Icon } from "./ftir/InstrumentHeader";
import ResponsePlot from "./linearity/ResponsePlot";
import PulseTiming from "./linearity/PulseTiming";
import { initialRate, initialResolution, minRate, maxRate, percent, rateLabel, response } from "./linearity/model";
import "./linearity/linearity.css";

function CountLoss({ result }) {
  const lost = -result.deviation;
  return (
    <div className="lin-loss">
      <div className="lin-dial">
        <svg viewBox="0 0 100 100" aria-hidden="true">
          <circle cx="50" cy="50" r="43" stroke="var(--lin-blue)" />
          <circle cx="50" cy="50" r="43" pathLength="100" stroke="var(--accent)"
            strokeDasharray={`${lost} 100`} transform="rotate(-90 50 50)" />
        </svg>
        <strong>{percent(lost)}</strong>
      </div>
      <div><h3>Count loss</h3><p>{rateLabel(result.missed)} missed</p></div>
    </div>
  );
}

function Settings({ rate, changeRate, resolution, setResolution, result }) {
  return (
    <section className="ftir-controls ftir-panel lin-settings" aria-label="Counting settings">
      <h2>Operating point</h2>
      <div className="lin-inputs">
        <Range label="Input count rate" value={Math.log10(rate)} format={() => rateLabel(rate)}
          min={Math.log10(minRate)} max={Math.log10(maxRate)} step={.01}
          onChange={value => changeRate(10 ** value)} />
        <div className="lin-presets" role="group" aria-label="Input rate presets">
          {[1e6, 20e6, 80e6].map(value => (
            <button key={value} onClick={() => changeRate(value)} aria-pressed={rate === value}>
              {rateLabel(value)}
            </button>
          ))}
        </div>
        <Range label="Pulse-pair resolution" min={5} max={100} unit=" ns"
          value={resolution} onChange={setResolution} />
        <div className="lin-limits"><span>5 ns</span><span>100 ns</span></div>
      </div>
      <CountLoss result={result} />
      <div className="lin-corrected"><span>Corrected rate</span><strong>{rateLabel(result.corrected)}</strong></div>
    </section>
  );
}

export default function PhotonCountingLinearity() {
  const [rate, changeRate] = useState(initialRate);
  const [resolution, setResolution] = useState(initialResolution);
  const [log, setLog] = useState(false);
  const [pair, setPair] = useState(false);
  const [running, setRunning] = useState(() => !matchMedia("(prefers-reduced-motion: reduce)").matches);
  const result = response(rate, resolution);

  useEffect(() => {
    const media = matchMedia("(prefers-reduced-motion: reduce)");
    const pause = () => { if (media.matches) setRunning(false); };
    media.addEventListener("change", pause);
    return () => media.removeEventListener("change", pause);
  }, []);

  function reset() {
    changeRate(initialRate);
    setResolution(initialResolution);
    setPair(false);
    setLog(false);
  }

  return (
    <div className="library ftir lin-page" data-running={running}>
      <div className="library-shell">
        <InstrumentHeader title={<>Photon counting <em>linearity</em></>}
          related={<Link to="/pmt"><Icon><path d="M2 14h5l3-10 4 16 3-6h5" /></Icon>PMT oscilloscope</Link>}
          running={running} activity="Pulse sweep" onToggle={() => setRunning(value => !value)}
          onReset={reset} resetLabel="Restore input rate, resolution and views" />
        <main>
          <div className="ftir-workspace">
            <ResponsePlot {...{ rate, resolution, result, log, setLog, changeRate }} />
            <Settings {...{ rate, changeRate, resolution, setResolution, result }} />
          </div>
          <PulseTiming {...{ rate, resolution, pair, setPair, running }} />
          <details className="ftir-notes">
            <summary>How to read the simulation</summary>
            <p>Drag across the curve to set the PMT input rate. Response compares output and input in millions of counts per second (Mcps). Deviation shows the percentage error on a logarithmic input axis.</p>
            <p>Each counted pulse starts a dead time τ equal to the pulse-pair resolution. A pulse in that interval is missed and leaves the recovery time unchanged. LLD marks the lower discriminator threshold.</p>
            <p>The train is a fixed example scaled to the selected rate. The pair is spaced one mean interval apart. Pulse shapes are schematic and the sweep is slowed for visibility. The short examples can differ from the average rates above.</p>
            <p>For independent arrivals at mean rate N, the model gives M = N / (1 + Nτ), with rates in counts per second and τ in seconds. The inverse N = M / (1 − Mτ) is exact here because the simulation knows τ. Near saturation, small errors in M or τ can strongly affect the correction.</p>
          </details>
        </main>
      </div>
    </div>
  );
}
