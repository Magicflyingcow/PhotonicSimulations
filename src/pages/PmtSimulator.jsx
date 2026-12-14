import React, { useEffect, useRef, useState } from "react";
import { Link } from "react-router-dom";
import InstrumentHeader, { Icon } from "./ftir/InstrumentHeader";
import Controls from "./pmt/Controls";
import Scope from "./pmt/Scope";
import Tube from "./pmt/Tube";
import { advance, createDetector, defaults, firstSweep } from "./pmt/model";
import "./pmt/pmt.css";

// Keep each rendered frame consistent while the detector continues sampling.
function snapshot({ time, tick, history, triggers, tracks, total }) {
  return { time, tick, history: history.slice(), triggers: triggers.slice(), tracks: tracks.slice(), total };
}

function useDetector(settings, running, speed) {
  const [initial] = useState(firstSweep);
  const detector = useRef(initial);
  const [frame, setFrame] = useState(() => snapshot(initial));
  const parameters = useRef(settings);
  useEffect(() => { parameters.current = settings; }, [settings]);

  useEffect(() => {
    if (!running) return;
    let id;
    let last = performance.now();
    function update(now) {
      const dt = Math.min(.1, (now - last) / 1000);
      if (dt > 0) {
        last = now;
        advance(detector.current, dt * speed, parameters.current);
        setFrame(snapshot(detector.current));
      }
      id = requestAnimationFrame(update);
    }
    id = requestAnimationFrame(update);
    return () => cancelAnimationFrame(id);
  }, [running, speed]);

  function reset() {
    detector.current = createDetector();
    setFrame(snapshot(detector.current));
  }
  return [frame, reset];
}

function Acquisition({ settings, speed, running, onToggle, children }) {
  const [frame, reset] = useDetector(settings, running, speed);
  return (
    <>
      <InstrumentHeader title={<>PMT <em>Oscilloscope</em></>} activity="Running" running={running}
        onToggle={onToggle} onReset={reset} resetLabel="Clear signal history"
        related={<Link to="/pmt-photon-counting">
          <Icon><path d="M2 17h4V6h4v11h4V6h4v11h4" /></Icon>Photon counting
        </Link>} />
      <main>
        <div className="ftir-workspace">
          <Scope state={frame} settings={settings} />
          {children}
        </div>
        <Tube time={frame.time} tracks={frame.tracks} />
        <details className="ftir-notes">
          <summary>How to read the oscilloscope</summary>
          <p>Both traces scroll from right to left. Pause and drag over them to inspect the voltage and TTL state at the same instant.</p>
          <p>The dashed line marks the trigger threshold. Each upward crossing outside the dead time starts a 3.3 V TTL pulse. The count rate covers the last simulated second. Peak voltage covers the visible window.</p>
          <p>Photon flux uses a logarithmic scale. Quantum efficiency sets the chance of releasing an electron. A dark count starts inside the tube without a photon.</p>
          <p>Transit times are stretched for visibility. At high rates, the animation shows a sample of events. The traces include every detected pulse. Reset clears the history and keeps your settings.</p>
        </details>
      </main>
    </>
  );
}

export default function PmtSimulator() {
  const [running, setRunning] = useState(() => !window.matchMedia("(prefers-reduced-motion: reduce)").matches);
  const [speed, setSpeed] = useState(1);
  const [settings, setSettings] = useState(defaults);

  function change(key, value) {
    setSettings(previous => {
      const next = { ...previous, [key]: value };
      if (next.fall <= next.rise) {
        if (key === "fall") next.rise = next.fall - .001;
        else next.fall = next.rise + .001;
      }
      return next;
    });
  }

  return (
    <div className="library ftir pmt">
      <div className="library-shell">
        <Acquisition settings={settings} running={running} speed={speed} onToggle={() => setRunning(v => !v)}>
          <Controls settings={settings} change={change} speed={speed} setSpeed={setSpeed} />
        </Acquisition>
      </div>
    </div>
  );
}
