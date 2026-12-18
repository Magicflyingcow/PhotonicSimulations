import React, { useEffect, useMemo, useRef, useState } from "react";
import { Link } from "react-router-dom";
import SiteHeader from "./library/SiteHeader";
import { Icon } from "./ftir/InstrumentHeader";
import { channels, duration, experiment, indexAt, phaseAt, phases } from "./nirs/model";
import { minSeparation, maxSeparation } from "./nirs/diffusion";
import { defaultIntegration, integrationTimes } from "./nirs/receiver";
import { Tissue } from "./nirs/Tissue";
import { Signals, Trend } from "./nirs/Plots";
import "./nirs/nirs.css";

function Geometry({ probe, setReflective, setSeparation, average }) {
  return (
    <div className="nir-geometry">
      <div role="group" aria-label="Probe geometry" className="nir-switch">
        <button aria-pressed={!probe} onClick={() => setReflective(false)}>Transmission</button>
        <button aria-pressed={!!probe} onClick={() => setReflective(true)}>Diffuse reflectance</button>
      </div>
      {probe ? (
        <>
          <label className="ftir-range" style={{ "--progress": (probe.separation - minSeparation) / (maxSeparation - minSeparation) * 100 + "%" }}>
            Source–detector separation <span className="ftir-value">{probe.separation} mm</span>
            <input type="range" aria-label="Source–detector separation" aria-valuetext={probe.separation + " mm"}
              min={minSeparation} max={maxSeparation} step="1" value={probe.separation}
              onChange={e => setSeparation(e.target.valueAsNumber)} />
          </label>
          <span>Effective path at 800 nm <b className="nir-value">{probe.pathLength(average[1], 1).toFixed(0)} mm</b></span>
        </>
      ) : <span>Opposite sides · 14 mm of tissue</span>}
    </div>
  );
}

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

function Probe({ sample, separation }) {
  const title = separation ? "Forearm cross-section" : "Hand cross-section";
  const description = separation
    ? `Three co-packaged LEDs and a silicon photodiode sit ${separation} mm apart on the same side of the forearm. Light scatters through tissue back to the detector.`
    : "Three LED dies in one package transmit light through skin, fat, vessels and hand muscle to a silicon photodiode on the opposite side.";
  const [focus, setFocus] = useState(-1);
  const [large, setLarge] = useState(false);
  const dialog = useRef(null);
  const drawing = (
    <svg viewBox="0 0 620 424" role="img" aria-label={description}>
      <Tissue sample={sample} time={sample.t} focus={focus} separation={separation} />
    </svg>
  );
  return (
    <section className="ftir-panel nir-probe">
      <div className="nir-head ftir-row">
        <h2>{title}</h2>
        <span className="ftir-row">{!separation && "Thumb web"}
          <button aria-label="Enlarge cross-section" onClick={() => { setLarge(true); dialog.current.showModal(); }}>
            <Icon><path d="M3 9V3h6m6 0h6v6m0 6v6h-6m-6 0H3v-6" /></Icon>
          </button>
        </span>
      </div>
      <div className="nir-diagram">{drawing}</div>
      <dialog className="nir-large" aria-label={title} ref={dialog} onClose={() => setLarge(false)}>
        <div className="ftir-row nir-head">
          <h2>{title}</h2>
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

function Settings({ effort, setEffort, rate, setRate, integrationMs, setIntegrationMs }) {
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
      <label>Integration per LED
        <select value={integrationMs} onChange={e => setIntegrationMs(Number(e.target.value))}>
          {integrationTimes.map(ms => <option key={ms} value={ms}>{ms} ms</option>)}
          <option value="0">Noise off</option>
        </select>
      </label>
    </div>
  );
}

function Notes({ reflective, detector }) {
  return (
    <details className="ftir-notes">
      <summary>How light reveals oxygenation and heart rate</summary>
      <p>This synthetic handgrip starts with 12 seconds of rest, followed by 24 seconds of muscle contraction and 24 seconds of recovery. The shaded band marks the grip. Trend shows each channel’s one-second mean across the full exercise. Select a phase or drag either trend to inspect a moment.</p>
      <p>Near-infrared spectroscopy (NIRS) measures wavelength-dependent absorption. The three LEDs fire in turn. One photodiode records {reflective ? "light scattered back to the same surface" : "the transmitted light"}. The colours distinguish invisible wavelengths, and the drawn paths represent scattered light.</p>
      <p>Deoxygenated haemoglobin (HHb) absorbs more strongly at 760 nm. Oxygenated haemoglobin (HbO₂) absorbs more strongly at 850 nm. Both absorb similarly near 800 nm. During a grip, oxygen extraction tends to reduce the 760 nm signal and increase the 850 nm signal.</p>
      {reflective ? (
        <>
          <p>Wider spacing favours longer, deeper paths but fewer photons reach the detector. The arcs illustrate this spread. The effective path is the sensitivity of the log signal to absorption (−∂ ln R / ∂μₐ), evaluated at the one-second mean current. It measures travel through tissue, not depth.</p>
          <p>A diffusion dipole models the forearm as a homogeneous half-space with a matched boundary. We assume reduced scattering μₛ′ = (λ / 800 nm)<sup>−1.2</sup> mm⁻¹, background absorption of 0.002 mm⁻¹ and a 4 mm² detector. The centre-to-centre spacing applies to all three LEDs.</p>
          <p>We invert the diffuse return at each wavelength using the selected spacing and known scattering, background and detector response. A single spacing cannot determine all these quantities independently. With noise off, adjusting spacing changes the current while preserving the recovered oxygenation.</p>
          <p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC6757447/">Diffuse reflectance model (Appendix B)</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3862167/">Optical pathlength</a></p>
        </>
      ) : (
        <p>For a 14 mm section with a pathlength factor of 3.6, the model converts current to absorbance using −log₁₀(I / I₀). Here I₀ includes the known background losses and detector response.</p>
      )}
      <p>Each LED has its own integration window within a 10 ms frame. Longer integration reduces noise. The photodiode model combines shot noise from the signal and 30 pA of dark current, thermal noise from a 1 GΩ shunt and the feedback resistor at 25 °C, and 3 fA/√Hz of amplifier noise. The mean dark offset is removed. Weak readings can fall below zero.</p>
      <p>Feedback resistance is fixed per recording at {detector.feedback < 1e6 ? "330 kΩ" : detector.feedback / 1e6 + " MΩ"}. It changes with probe geometry to accommodate the signal range. {detector.bandwidth > 0 ? `The noise bandwidth is ${detector.bandwidth} Hz, half the reciprocal of integration time.` : "Detector noise is disabled."} DC SNR compares the one-second mean photocurrent with the predicted RMS noise of one reading. The pulse is only a fraction of that mean.</p>
      <p>These are illustrative receiver specifications. The simulation excludes ambient light, motion, drift and digitisation. <a href="https://hub.hamamatsu.com/us/en/technical-notes/detector-selection/guide-to-detector-selection.html">Photodiode noise reference</a></p>
      <p>We average the last 100 ms of current before estimating concentrations. A least-squares fit to all three channels gives HbO₂ and HHb. Tissue saturation is 100 × HbO₂ / (HbO₂ + HHb).</p>
      <p>Each pulse adds arterial blood and briefly reduces detected light. Pulse mode shows the percentage change from a trailing one-second mean. Markers identify peaks in the recovered total haemoglobin. Heart rate is 60 divided by the mean of the last three beat intervals in seconds. Eight seconds of simulated rest initialise the signals.</p>
      <p>The model assumes 1 mW per LED and 100 aligned samples per second per channel. It simplifies scattering, omits myoglobin and uses illustrative physiology. This calibrated tissue estimate is distinct from arterial SpO₂. For education only.</p>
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
  const [integrationMs, setIntegrationMs] = useState(defaultIntegration);
  const [mode, setMode] = useState("Current");
  const [reflective, setReflective] = useState(false);
  const [separation, setSeparation] = useState(25);
  const distance = reflective ? separation : null;
  const data = useMemo(() => experiment(effort, rate, integrationMs, distance), [effort, rate, integrationMs, distance]);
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
          <Geometry probe={data.probe} average={data.result[index].average}
            setReflective={setReflective} setSeparation={setSeparation} />
          <Protocol time={time} seek={seek} speed={speed} setSpeed={setSpeed} />
          <div className="nir-grid">
            <Probe sample={data.samples[index]} separation={distance} />
            <Signals data={data} index={index} mode={mode} setMode={setMode} />
            <Trend data={data} index={index} metric="saturation" seek={seek} />
            <Trend data={data} index={index} metric="bpm" seek={seek} />
          </div>
          <Settings {...{ effort, setEffort, rate, setRate, integrationMs, setIntegrationMs }} />
          <Notes reflective={reflective} detector={data.detector} />
        </main>
      </div>
    </div>
  );
}
