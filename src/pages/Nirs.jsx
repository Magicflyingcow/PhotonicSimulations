import React, { useEffect, useMemo, useRef, useState } from "react";
import { Link } from "react-router-dom";
import SiteHeader from "./library/SiteHeader";
import { Icon } from "./ftir/InstrumentHeader";
import { channels, duration, experiment, indexAt, phaseAt, phases } from "./nirs/model";
import { Tissue } from "./nirs/Tissue";
import { Signals, Trend } from "./nirs/Plots";
import "./nirs/nirs.css";

function Protocol({ time, speed, setSpeed, seek }) {
  return (
    <div className="nir-protocol">
      <div role="group" aria-label="Exercise phase" className="nir-switch">
        {phases.map(({ name, start }, i) =>
          <button key={name} aria-pressed={phaseAt(time) === i} onClick={() => seek(start)}>{name}</button>)}
      </div>
      <label className="ftir-range" style={{ "--progress": time / duration * 100 + "%" }}>
        <input type="range" min="0" max={duration} step=".1" aria-label="Simulation time"
          aria-valuetext={time.toFixed(1) + " seconds"} value={time.toFixed(1)} onChange={e => seek(e.target.valueAsNumber)} />
      </label>
      <span className="nir-value">{time.toFixed(1)} / {duration} s</span>
      <select aria-label="Playback speed" value={speed} onChange={e => setSpeed(Number(e.target.value))}>
        {[.5, 1, 2, 4].map(n => <option key={n} value={n}>{n}×</option>)}
      </select>
    </div>
  );
}

function Probe({ sample }) {
  const [focus, setFocus] = useState(-1);
  const [large, setLarge] = useState(false);
  const dialog = useRef(null);
  const drawing = (
    <svg viewBox="0 0 620 424" role="img" aria-label="Three LED dies in one package transmit light through skin, fat, vessels and hand muscle to a silicon photodiode on the opposite side.">
      <Tissue sample={sample} time={sample.t} focus={focus} />
    </svg>
  );
  return (
    <section className="ftir-panel nir-probe">
      <div className="nir-head ftir-row">
        <h2>Hand cross-section</h2>
        <span className="ftir-row">Thumb web
          <button aria-label="Enlarge cross-section" onClick={() => { setLarge(true); dialog.current.showModal(); }}>
            <Icon><path d="M3 9V3h6m6 0h6v6m0 6v6h-6m-6 0H3v-6" /></Icon>
          </button>
        </span>
      </div>
      <div className="nir-diagram">{drawing}</div>
      <dialog className="nir-large" aria-label="Hand cross-section" ref={dialog} onClose={() => setLarge(false)}>
        <div className="ftir-row nir-head">
          <h2>Hand cross-section</h2>
          <button onClick={() => dialog.current.close()}>Close</button>
        </div>
        <div>{large && drawing}</div>
      </dialog>
      <div className="nir-focus ftir-row">
        <span>Light paths</span>
        <div role="group" aria-label="Highlight light path" className="nir-switch">
          <button aria-pressed={focus === -1} onClick={() => setFocus(-1)}>All</button>
          {channels.map(({ nm, colour }, i) => (
            <button key={nm} aria-pressed={focus === i} onClick={() => setFocus(i)} style={{ "--selected": colour }}>
              {nm}<span> nm</span>
            </button>
          ))}
        </div>
      </div>
    </section>
  );
}

function Settings({ effort, setEffort, rate, setRate, noise, setNoise }) {
  return (
    <div className="nir-settings">
      <label className="ftir-range" style={{ "--progress": effort + "%" }}>
        Grip effort <span className="ftir-value">{effort}%</span>
        <input type="range" aria-label="Grip effort" min="0" max="100" step="5" value={effort}
          onChange={e => setEffort(e.target.valueAsNumber)} />
      </label>
      <label className="ftir-range" style={{ "--progress": (rate - 50) * 2 + "%" }}>
        Resting heart rate <span className="ftir-value">{rate} bpm</span>
        <input type="range" aria-label="Resting heart rate" min="50" max="100" step="1" value={rate}
          onChange={e => setRate(e.target.valueAsNumber)} />
      </label>
      <label>Detector noise
        <select value={noise} onChange={e => setNoise(Number(e.target.value))}>
          <option value="0">Off</option><option value="0.0008">Low</option><option value="0.004">High</option>
        </select>
      </label>
    </div>
  );
}

function Notes() {
  return (
    <details className="ftir-notes">
      <summary>How light reveals oxygenation and heart rate</summary>
      <p>This synthetic handgrip starts with 12 seconds of rest, followed by 24 seconds of muscle contraction and 24 seconds of recovery. The shaded band marks the grip. Trend shows each channel’s one-second mean across the full exercise. Select a phase or drag either trend to inspect a moment.</p>
      <p>Near-infrared spectroscopy (NIRS) measures wavelength-dependent absorption. The three LEDs fire in turn. One photodiode records the transmitted light. The colours distinguish invisible wavelengths, and the drawn paths represent scattered light.</p>
      <p>Deoxygenated haemoglobin (HHb) absorbs more strongly at 760 nm. Oxygenated haemoglobin (HbO₂) absorbs more strongly at 850 nm. Both absorb similarly near 800 nm. During a grip, oxygen extraction tends to reduce the 760 nm signal and increase the 850 nm signal.</p>
      <p>For each wavelength, the model converts current to absorbance using −log₁₀(I / I₀). A least-squares fit to all three channels gives HbO₂ and HHb. Tissue saturation is 100 × HbO₂ / (HbO₂ + HHb). Here I₀ includes the known background losses and detector response.</p>
      <p>Each pulse adds arterial blood and briefly reduces transmission. Pulse mode shows the percentage change from a trailing one-second mean. Markers identify peaks in the recovered total haemoglobin. Heart rate is 60 divided by the mean of the last three beat intervals in seconds. Eight seconds of simulated rest initialise the signals.</p>
      <p>The model assumes a 14 mm soft-tissue section, a pathlength factor of 3.6, 1 mW per LED and 100 aligned samples per second per channel. It simplifies scattering, omits myoglobin and uses illustrative physiology. This calibrated tissue estimate is distinct from arterial SpO₂. For education only.</p>
      <p><a href="https://omlc.org/spectra/hemoglobin/summary.html">Haemoglobin spectra</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7739319/">Muscle NIRS</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC11860420/">Handgrip responses</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7146569/">Optical pulse detection</a></p>
    </details>
  );
}

export default function Nirs() {
  const [time, setTime] = useState(0);
  const [running, setRunning] = useState(() => !window.matchMedia("(prefers-reduced-motion: reduce)").matches);
  const [speed, setSpeed] = useState(1);
  const [effort, setEffort] = useState(70);
  const [rate, setRate] = useState(72);
  const [noise, setNoise] = useState(.0008);
  const [mode, setMode] = useState("Current");
  const data = useMemo(() => experiment(effort, rate, noise), [effort, rate, noise]);
  const complete = time >= duration;
  const index = indexAt(time);
  useEffect(() => { window.scrollTo(0, 0); }, []);
  useEffect(() => {
    if (!running || complete) return;
    let frame, last = performance.now();
    function tick(now) {
      const elapsed = now - last;
      if (elapsed >= 30) {
        setTime(t => Math.min(duration, t + Math.min(elapsed, 200) * speed / 1000));
        last = now;
      }
      frame = requestAnimationFrame(tick);
    }
    frame = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(frame);
  }, [running, complete, speed]);
  function seek(t) {
    setRunning(false);
    setTime(Math.max(0, Math.min(duration, t)));
  }
  function restart() {
    setTime(0);
    setRunning(true);
  }
  return (
    <div className="library ftir nir">
      <div className="library-shell">
        <SiteHeader><Link to="/medical-imaging">Medical imaging</Link></SiteHeader>
        <main>
          <div className="ftir-heading ftir-row">
            <h1>Near-infrared spectroscopy</h1>
            <div className="ftir-actions">
              <span className="ftir-status" role="status" data-live={running && !complete}>{complete ? "Complete" : running ? "Running" : "Paused"}</span>
              <button className="ftir-play" onClick={() => complete ? restart() : setRunning(!running)}>
                <Icon><path d={running && !complete ? "M8 5v14M16 5v14" : "m6 4 13 8-13 8z"} strokeWidth="2.5" /></Icon>
                {complete ? "Replay" : running ? "Pause" : "Play"}
              </button>
              <button onClick={() => seek(0)}><Icon><path d="M3 11a9 9 0 1 1 2 7M3 4v7h7" /></Icon>Reset</button>
            </div>
          </div>
          <Protocol time={time} seek={seek} speed={speed} setSpeed={setSpeed} />
          <div className="nir-grid">
            <Probe sample={data.samples[index]} />
            <Signals data={data} index={index} mode={mode} setMode={setMode} />
            <Trend data={data} index={index} metric="saturation" seek={seek} />
            <Trend data={data} index={index} metric="bpm" seek={seek} />
          </div>
          <Settings {...{ effort, setEffort, rate, setRate, noise, setNoise }} />
          <Notes />
        </main>
      </div>
    </div>
  );
}
