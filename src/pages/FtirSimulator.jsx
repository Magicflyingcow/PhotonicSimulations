import React, { useEffect, useMemo, useRef, useState } from "react";
import { Link } from "react-router-dom";
import Brand from "./library/Brand";
import Controls from "./ftir/Controls";
import Optics from "./ftir/Optics";
import Trace from "./ftir/Trace";
import {
  advance, defaults, estimateResolutionNm, initialFrame, mapPdToAlpha, prepareScan,
  samplesRequired, SENSOR_MIN_NM, SENSOR_MAX_NM, spectrumOf, VCSEL_NM,
} from "./ftir/model";
import "./library/library.css";
import "./ftir/ftir.css";

function Icon({ children }) {
  return (
    <svg aria-hidden="true" width="18" height="18" viewBox="0 0 24 24"
      fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round">
      {children}
    </svg>
  );
}

function Channels({ label, names, visible, onChange }) {
  return (
    <div role="group" className="ftir-channels" aria-label={label}>
      {names.map((name, i) => (
        <button key={name} type="button" aria-pressed={visible[i]} onClick={() => {
          // If only one trace is visible, switching it off selects the other.
          const next = [...visible];
          next[i] = !visible[i];
          if (!next.some(Boolean)) next[1 - i] = true;
          onChange(next);
        }}>{name}</button>
      ))}
    </div>
  );
}

function useScan({ amplitude, samples, sources, frequency, noise, averages }, running, reset) {
  const seed = useMemo(() => initialFrame(prepareScan(amplitude, samples, sources)),
    [amplitude, samples, sources, reset]);
  const [frame, setFrame] = useState(seed);
  const current = useRef(seed);
  useEffect(() => {
    current.current = seed;
    setFrame(seed);
  }, [seed]);

  useEffect(() => {
    if (!running || !frequency) return;
    let request;
    let last = performance.now();
    function animate(now) {
      // Limit expensive trace updates and avoid replaying a background tab.
      const elapsed = now - last;
      if (elapsed >= 1000 / 35) {
        last = now;
        const increment = 2 * frequency * Math.min(elapsed, 100) / 1000;
        current.current = advance(current.current, increment, noise, averages);
        setFrame(current.current);
      }
      request = requestAnimationFrame(animate);
    }
    request = requestAnimationFrame(animate);
    return () => cancelAnimationFrame(request);
  }, [running, frequency, noise, averages, seed]);
  return frame.scan === seed.scan ? frame : seed;
}

const Spectrum = React.memo(function Spectrum({ completed, dx, apodize, zeroFillFactor, amplitude, setSettings }) {
  const { wavelengths, intensity } = spectrumOf(completed, dx, apodize, zeroFillFactor);
  const minimum = samplesRequired(amplitude);
  const peak = Math.max(0, ...intensity);
  const ceiling = peak ? Number((peak * 1.08).toPrecision(2)) : 1;
  return (
    <section className="ftir-panel ftir-output">
      <div className="ftir-row">
        <h2>Spectrum</h2>
        <span className="ftir-note">FFT · 1100–2500 nm</span>
      </div>
      {completed.length < minimum ? (
        <div className="ftir-warning">
          <p role="status">This mirror travel needs more samples to resolve the full wavelength range.</p>
          <button type="button" onClick={() => setSettings(prev => ({ ...prev, samples: minimum }))}>
            Use {minimum} samples
          </button>
        </div>
      ) : (
        <>
          <p>Relative amplitude</p>
          <Trace x={wavelengths} domain={[SENSOR_MIN_NM, SENSOR_MAX_NM]} axis="Wavelength" unit="nm"
            series={[{ name: "FFT", data: intensity, color: "#147875" }]} ceiling={ceiling} />
        </>
      )}
    </section>
  );
});

function Instrument({ settings, setSettings, running, reset, children }) {
  const [beams, setBeams] = useState([true, true]);
  const [channels, setChannels] = useState([true, false]);
  const { amplitude, frequency, apodize, zeroFillFactor, sources } = settings;
  const illuminated = sources.halogenMag + sources.xenonMag + sources.laserMag > 0;
  const { scan, phase, index, ir, si, completed } = useScan(settings, running, reset);
  const displacement = scan.opd[index] / 2;
  const resolution = estimateResolutionNm(VCSEL_NM, amplitude);
  const series = [
    { name: "InGaAs", data: ir, color: "#b44227" },
    { name: "Si", data: si, color: "#087e84" },
  ].filter((_, i) => channels[i]);

  return (
    <>
      <div className="ftir-workspace">
        <section className="ftir-panel ftir-bench" aria-label="Optical layout">
          <div className="ftir-row">
            <span className="ftir-figure">Fig. 01 <span>/</span> Optical layout</span>
            <Channels label="Light paths" names={["Measurement", "Reference"]} visible={beams} onChange={setBeams} />
          </div>
          <svg className="ftir-diagram" data-active={running && frequency > 0} viewBox="0 -9 360 202"
            role="img" aria-label="Michelson interferometer with a moving MEMS mirror, fixed mirror and VCSEL reference">
            <Optics detailed showIR={beams[0] && illuminated} showReference={beams[1]}
              offset={10 * displacement / amplitude} irLevel={mapPdToAlpha(ir[index])} referenceLevel={mapPdToAlpha(si[index])} />
          </svg>
          <dl className="ftir-metrics">
            <div><dt>Mirror position</dt><dd>{displacement.toFixed(2)} <span>µm</span></dd></div>
            <div><dt>Path difference</dt><dd>{scan.opd[index].toFixed(2)} <span>µm</span></dd></div>
            <div title={`At ${VCSEL_NM} nm · ${resolution.dv.toFixed(2)} cm⁻¹`}>
              <dt>Resolution</dt><dd>{resolution.dLambda.toFixed(2)} <span>nm</span></dd>
            </div>
          </dl>
        </section>
        {children}
      </div>
      <div className="ftir-outputs">
        <section className="ftir-panel ftir-output">
          <div className="ftir-row">
            <h2>Interferogram</h2>
            <Channels label="Detector traces" names={["InGaAs", "Si"]} visible={channels} onChange={setChannels} />
          </div>
          <p>Relative intensity</p>
          <Trace x={scan.opd} domain={[-2 * amplitude, 2 * amplitude]} axis="Optical path difference" unit="µm"
            series={series} cursor={index} reverse={phase >= 1} ceiling={2.2} />
        </section>
        <Spectrum amplitude={amplitude} setSettings={setSettings} completed={completed} dx={scan.dx} apodize={apodize} zeroFillFactor={zeroFillFactor} />
      </div>
    </>
  );
}

export default function FtirSimulator() {
  const [settings, setSettings] = useState(defaults);
  const [running, setRunning] = useState(() => !window.matchMedia("(prefers-reduced-motion: reduce)").matches);
  const [reset, setReset] = useState(0);
  return (
    <div className="library ftir">
      <div className="library-shell">
        <header className="library-header">
          <Brand />
          <nav aria-label="Simulator navigation">
            <Link to="/"><Icon><path d="M20 12H4m7-7-7 7 7 7" /></Icon>Simulation library</Link>
            <Link to="/ftir/fourier-insight">
              <Icon><path d="M12 6Q8 3 2 5v14q6-2 10 1 4-3 10-1V5q-6-2-10 1v14" /></Icon>Fourier guide
            </Link>
          </nav>
        </header>
        <main>
          <div className="ftir-heading ftir-row">
            <h1>FTIR <em>Interferometer</em></h1>
            <div className="ftir-actions">
              <span className="ftir-status" data-live={running && settings.frequency > 0}>
                {!running ? "Paused" : settings.frequency ? "Scanning" : "Stationary"}
              </span>
              <button type="button" className="ftir-play" onClick={() => setRunning(v => !v)}>
                {running ? <><Icon><path d="M8 5v14M16 5v14" strokeWidth="3" /></Icon>Pause</>
                  : <><Icon><path d="m6 4 13 8-13 8z" fill="currentColor" /></Icon>Run</>}
              </button>
              <button type="button" title="Restart scan with current settings" onClick={() => setReset(n => n + 1)}>
                <Icon><path d="M3 11a9 9 0 1 1 2 7M3 4v7h7" /></Icon>Reset
              </button>
            </div>
          </div>
          <Instrument settings={settings} setSettings={setSettings} running={running} reset={reset}>
            <Controls settings={settings} setSettings={setSettings} />
          </Instrument>
          <details className="ftir-notes">
            <summary>How to read the scan</summary>
            <p>The light travels to the mirror and back. The optical path difference is twice the mirror displacement. At zero difference, the wavelengths line up to form the central peak.</p>
            <p>The red beam measures the sample. The teal laser tracks the mirror. Use the coloured dots to show or hide beams and detector traces. The diagram exaggerates mirror travel and separates the beams for clarity.</p>
            <p>The spectrum starts with a simulated trace and updates at each turn. More mirror travel improves resolution. Zero-filling adds points between frequencies without improving resolution.</p>
            <p>Estimated resolution at {VCSEL_NM} nm is {estimateResolutionNm(VCSEL_NM, settings.amplitude).dv.toFixed(2)} cm⁻¹.</p>
          </details>
        </main>
      </div>
    </div>
  );
}
