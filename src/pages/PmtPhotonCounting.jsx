import React, { useEffect, useMemo, useState } from "react";
import { Link } from "react-router-dom";
import Brand from "./library/Brand";
import { Icon } from "./ftir/InstrumentHeader";
import Controls from "./snr/Controls";
import Comparison from "./snr/Comparison";
import { Chart, Legend, format } from "./snr/Chart";
import { defaults, presets, simulate, traces } from "./snr/model";
import "./snr/snr.css";

// A shared clock keeps the two plots aligned. Playback never changes the sample.
function usePlayhead(active) {
  const [phase, setPhase] = useState(null);
  useEffect(() => {
    if (!active) return;
    let id, previous = performance.now();
    function tick(now) {
      if (now - previous >= 32) {
        const advance = Math.min(100, now - previous) / 8000;
        setPhase(f => ((f ?? 0) + advance) % 1);
        previous = now;
      }
      id = requestAnimationFrame(tick);
    }
    id = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(id);
  }, [active]);
  return phase;
}

function Flash({ sample, settings, subtract, pending, playing, setPlaying }) {
  const [hidden, setHidden] = useState([]);
  useEffect(() => setHidden([]), [subtract, settings.saturation]);
  const [index, setIndex] = useState(null);
  const [[start, end], setWindow] = useState([0, settings.bins]);
  const binMs = 1000 / settings.bins;
  const series = useMemo(() => traces(sample.data, subtract, settings.saturation), [sample, subtract, settings.saturation]);
  const visible = useMemo(() => series.filter(s => !hidden.includes(s.label)), [series, hidden]);
  const playhead = usePlayhead(playing && index === null);
  const bin = index ?? start + Math.floor((playhead ?? 0) * (end - start));
  const time = format((bin + 1) * binMs) + " ms";
  const chart = {
    series: visible, start, end, playhead, index, setIndex, onZoom: setWindow,
    xLabel: f => Number(((start + f * (end - start)) * binMs).toFixed(2)),
    pointLabel: i => format((i + .5) * binMs) + " ms",
  };
  return (
    <section className="ftir-panel snr-flash" aria-label="Chemiluminescence flash">
      <div className="snr-paper">
        <div className="ftir-row snr-plot-head">
          <h2>One-second flash</h2>
          <button className="snr-sweep" onClick={() => { setIndex(null); setPlaying(v => !v); }}>
            <Icon>{playing ? <path d="M8 5v14M16 5v14" strokeWidth="3" /> : <path d="m6 4 13 8-13 8z" fill="currentColor" />}</Icon>
            {playing ? "Pause" : "Play"}
          </button>
        </div>
        <div className="snr-track">
          <Legend {...{ series, hidden, setHidden }} />
          <span className="snr-time" title="Time at end of bin">{playhead === null && index === null ? "1,000 ms" : time}</span>
        </div>
        <Chart {...chart} title={`Counts / ${format(binMs)} ms`} />
        <Chart {...chart} title="Cumulative counts" field="cumulative" pointLabel={i => format((i + 1) * binMs) + " ms"} />
        <div className="ftir-row snr-chart-foot">
          <span>Time (ms)</span>
          {start || end !== settings.bins
            ? <button onClick={() => { setIndex(null); setWindow([0, settings.bins]); }}>Reset zoom</button>
            : <span>Drag to zoom</span>}
        </div>
      </div>
      {pending && <p role="status" className="snr-pending">Settings changed. Apply to update the results.</p>}
      <dl className="ftir-metrics">
        <div><dt>Expected SNR</dt><dd>{sample.expected.snr.toFixed(2)}</dd></div>
        <div><dt>Simulated SNR</dt><dd>{sample.observed.snr.toFixed(2)}</dd></div>
        <div><dt>Detected signal</dt><dd>{sample.observed.signal.toLocaleString("en-GB")}</dd></div>
      </dl>
    </section>
  );
}

const quantities = [
  ["Signal", "signal"], ["Background", "background"], ["Dark", "dark"], ["Total", "total"],
  ["Poisson SNR", "poisson"], ["Counting SNR", "snr"],
];

function Readout({ sample, settings }) {
  return (
    <section className="ftir-panel snr-readout">
      <div className="ftir-row">
        <h2>Count breakdown</h2>
        <span>{settings.saturation ? "Saturation on" : "Saturation off"} · Seed {settings.seed}</span>
      </div>
      <table>
        <thead><tr><th scope="col">1 second</th>{quantities.map(([name]) => <th key={name} scope="col">{name}</th>)}</tr></thead>
        <tbody>
          {["expected", "observed"].map(key => (
            <tr key={key}>
              <th scope="row">{key === "expected" ? "Expected" : "Simulated"}</th>
              {quantities.map(([name, prop]) => (
                <td key={prop} data-name={name}>{sample[key][prop].toLocaleString("en-GB", {
                  maximumFractionDigits: 2, minimumFractionDigits: prop === "poisson" || prop === "snr" ? 2 : 0,
                })}</td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </section>
  );
}

function Notes() {
  return (
    <details className="ftir-notes">
      <summary>How the signal-to-noise ratio is calculated</summary>
      <p>For a one-second exposure, S is detected signal, B is background and D is dark counts. Quantum efficiency converts incident signal and background photons into counts. Dark counts arise in the detector.</p>
      <p><strong>Counting SNR = S / √(S + 2(B + D))</strong> includes the noise of an independent, equal-duration blank. Poisson SNR = S / √(S + B + D) uses one exposure. The simulated ratios use the counts drawn for this run.</p>
      <p>The chemiluminescence flash rises over 30 ms and decays with a 250 ms time constant. Each bin gets independent Poisson samples with a Gaussian approximation above 60 expected counts. Subtraction removes expected dark and background counts from the plots only.</p>
      <p>Optional saturation uses the same H11870 dead-time estimate for all PMTs. The SiPM approximation assumes 229,296 available pixels per bin, so the bin width affects saturation. Presets are illustrative values at 420 nm.</p>
      <a href="https://www.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/etd/PMT_handbook_v4E.pdf" target="_blank" rel="noreferrer">Hamamatsu PMT Handbook · Eq. 6-6 ↗</a>
    </details>
  );
}

export default function PmtPhotonCounting() {
  const [playing, setPlaying] = useState(() => !matchMedia("(prefers-reduced-motion: reduce)").matches);
  useEffect(() => {
    const media = matchMedia("(prefers-reduced-motion: reduce)");
    const pause = () => { if (media.matches) setPlaying(false); };
    media.addEventListener("change", pause);
    return () => media.removeEventListener("change", pause);
  }, []);

  const [comparing, setComparing] = useState(false);
  const [choices, setChoices] = useState(() => presets.slice(0, 3).map(p => ({ ...defaults, ...p })));
  const [settings, setSettings] = useState(defaults);
  const [revision, setRevision] = useState(0);
  const [applied, setApplied] = useState(defaults);
  const [auto, setAuto] = useState(true);
  const [subtract, setSubtract] = useState(true);
  const sample = useMemo(() => simulate(applied), [applied]);
  const pending = Object.keys(defaults).some(key => settings[key] !== applied[key]);

  function change(patch) {
    const next = { ...settings, ...patch };
    setSettings(next);
    if (auto) setApplied(next);
  }
  function reset() {
    setSettings(defaults);
    setApplied(defaults);
    setAuto(true);
    setSubtract(true);
    setRevision(value => value + 1);
  }
  function run(fresh) {
    const next = fresh ? { ...settings, seed: crypto.getRandomValues(new Uint32Array(1))[0] } : settings;
    setSettings(next);
    setApplied(next);
  }
  function updateAuto(enabled) {
    setAuto(enabled);
    if (enabled) setApplied(settings);
  }

  return (
    <div className="library ftir snr-page">
      <div className="library-shell">
        <header className="library-header">
          <Brand />
          <nav aria-label="Simulator navigation">
            <Link to="/"><Icon><path d="M20 12H4m7-7-7 7 7 7" /></Icon>Simulation library</Link>
            <Link to="/photon-counting-linearity"><Icon><path d="M3 3v18h18M4 19Q10 6 21 6" /></Icon>PMT linearity</Link>
          </nav>
        </header>
        <main>
          <div className="ftir-heading ftir-row">
            <h1>Photon counting <em>SNR</em></h1>
            <div className="snr-tabs" role="group" aria-label="View">
              <button aria-pressed={!comparing} onClick={() => setComparing(false)}>
                <Icon><path d="M3 19V9m5 10V4m5 15V7m5 12v-7m4 7v-3" /></Icon>Simulation
              </button>
              <button aria-pressed={comparing} onClick={() => setComparing(true)}>
                <Icon><path d="M3 4h18v16H3zM9 4v16M15 4v16" /></Icon>Compare
              </button>
            </div>
          </div>
          {comparing ? <Comparison {...{ choices, setChoices }} /> : (
            <>
              <div className="ftir-workspace">
                <Flash key={revision + "-" + applied.bins} settings={applied} {...{ sample, subtract, pending, playing, setPlaying }} />
                <Controls {...{ settings, change, reset, auto, subtract, setSubtract, pending, run }} setAuto={updateAuto} />
              </div>
              <Readout sample={sample} settings={applied} />
            </>
          )}
          <Notes />
        </main>
      </div>
    </div>
  );
}
