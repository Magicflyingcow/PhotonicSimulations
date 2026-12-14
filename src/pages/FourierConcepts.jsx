import React, { useEffect, useMemo, useState } from "react";
import { Link } from "react-router-dom";
import InstrumentHeader from "./ftir/InstrumentHeader";
import Trace from "./ftir/Trace";
import { components, sampleCount, superpose, visibleBand, visibleSpectrum } from "./ftir/fourier";
import "./ftir/fourier.css";

const initialExtent = 6;
const initialLevels = components.map(c => c.amplitude);
const initialVisibility = components.map(() => true);
const spectrumTicks = Array.from({ length: 7 }, (_, i) => i / 6);
const signed = n => Math.abs(n) < .005 ? "0.00" : (n > 0 ? "+" : "") + n.toFixed(2);
const heightAt = (value, isSum) => 50 - (isSum ? 46 / 3 : 33) * value;

const Wave = React.memo(function Wave({ values, isSum }) {
  const points = Array.from(values, (value, i) => `${i},${heightAt(value, isSum).toFixed(2)}`);
  return (
    <svg viewBox={`0 0 ${sampleCount} 100`} preserveAspectRatio="none" aria-hidden="true">
      <path d={`M0 50h${sampleCount}`} stroke="#9a8977" vectorEffect="non-scaling-stroke" opacity=".45" />
      <polyline points={points.join(" ")} fill="none" stroke="currentColor"
        strokeWidth={isSum ? 2.4 : 1.8} strokeLinejoin="round" vectorEffect="non-scaling-stroke" />
    </svg>
  );
});

function WaveMixer({ running, pause, levels, setLevels, visible, setVisible, extent, signal }) {
  const [position, setPosition] = useState(0);
  const { waves, sum, opd } = signal;
  const index = Math.round(position);
  const cursor = `${100 * index / sampleCount}%`;
  const rows = [...components, { name: "Interferogram", color: "#332a22" }];

  useEffect(() => {
    if (!running) return;
    let id;
    let last = performance.now();
    function step(now) {
      const dt = Math.max(0, Math.min(now - last, 100));
      setPosition(previous => (previous + sampleCount * dt / 8000) % sampleCount);
      last = now;
      id = requestAnimationFrame(step);
    }
    id = requestAnimationFrame(step);
    return () => cancelAnimationFrame(id);
  }, [running, setPosition]);

  return (
    <section className="ftir-panel fourier-mixer" aria-label="Superposition">
      <div className="ftir-row fourier-intro">
        <div>
          <h2>Superposition</h2>
          <p>Adjust a wave or drag across the graph to see how the signals add up.</p>
        </div>
        <span className="fourier-position">Path difference <b>{signed(opd[index])} µm</b></span>
      </div>
      <div className="fourier-traces">
        {rows.map(({ name, nm, color }, i) => {
          const isSum = !nm;
          const values = isSum ? sum : waves[i];
          const enabled = isSum || visible[i];
          return (
            <div key={name} className={`fourier-row ${isSum ? "fourier-total" : ""}`} style={{ "--wave": color }}>
              <div className="fourier-control">
                {isSum ? (
                  <div>
                    <h3>Interferogram</h3>
                    <span>Combined signal</span>
                  </div>
                ) : (
                  <>
                    <button type="button" role="switch" aria-checked={enabled} aria-label={`${name}, ${nm} nm`}
                      onClick={() => setVisible(visible.map((v, j) => j === i ? !v : v))}>
                      <i aria-hidden="true" />{name} <span>{nm} nm</span>
                    </button>
                    <label className="ftir-range">
                      <input type="range" min={0} max={1} step={.01} aria-label={`${name} amplitude`}
                        value={levels[i]} disabled={!enabled} style={{ "--progress": `${levels[i] * 100}%` }}
                        onChange={e => setLevels(levels.map((v, j) => j === i ? e.target.valueAsNumber : v))} />
                      <span>{levels[i].toFixed(2)}</span>
                    </label>
                  </>
                )}
              </div>
              <div className="fourier-signal">
                <Wave values={values} isSum={isSum} />
                <div className="fourier-sweep" style={{ left: cursor }}>
                  {enabled && <i style={{ top: `${heightAt(values[index], isSum)}%` }} />}
                </div>
                <input className="fourier-scrub" type="range" aria-label={`${name} optical path difference`}
                  min={0} max={sampleCount} value={index}
                  aria-valuetext={`${opd[index].toFixed(3)} µm, ${name} ${values[index].toFixed(3)}`}
                  onPointerDown={pause} onChange={event => { pause(); setPosition(event.target.valueAsNumber); }} />
              </div>
              <span className="fourier-current">{enabled ? signed(values[index]) : "Off"}</span>
            </div>
          );
        })}
      </div>
      <div className="fourier-axis">
        {[-extent, -extent / 2, 0, extent / 2, extent].map(x => <span key={x}>{x}</span>)}
      </div>
      <p className="fourier-axis-title">Optical path difference (µm)</p>
    </section>
  );
}

const Spectrum = React.memo(function Spectrum({ signal, extent, setExtent }) {
  const { wavelengths, intensity } = visibleSpectrum(signal.sum, signal.step);
  return (
    <div className="ftir-workspace fourier-spectrum">
      <section className="ftir-panel ftir-output">
        <div className="ftir-row">
          <h2>Visible spectrum</h2>
          <span className="ftir-note">FFT · 400–700 nm</span>
        </div>
        <p>Relative amplitude</p>
        <Trace x={wavelengths} axis="Wavelength" unit="nm" domain={visibleBand} ceiling={Math.max(...intensity) > 1.2 ? 1.6 : 1.2}
          gradient={components} xTicks={spectrumTicks} series={[{ name: "FFT", data: intensity }]} />
      </section>
      <section className="ftir-panel fourier-range">
        <h2>Scan range</h2>
        <p>The Fourier transform separates the combined signal into peaks. A longer scan makes nearby peaks easier to distinguish.</p>
        <div role="group" aria-label="Scan range">
          {[2, initialExtent, 10].map(n => (
            <button key={n} type="button" aria-pressed={n === extent} onClick={() => setExtent(n)}>±{n} µm</button>
          ))}
        </div>
        <Link to="/ftir">Try the FTIR simulator <span aria-hidden="true">→</span></Link>
      </section>
    </div>
  );
});

export default function FourierConcepts() {
  const [running, setRunning] = useState(() => !window.matchMedia("(prefers-reduced-motion: reduce)").matches);
  const [scanId, setScanId] = useState(0);
  const [extent, setExtent] = useState(initialExtent);
  const [levels, setLevels] = useState(initialLevels);
  const [visible, setVisible] = useState(initialVisibility);
  const signal = useMemo(() => superpose(extent, levels.map((v, i) => visible[i] ? v : 0)), [extent, levels, visible]);

  function reset() {
    setScanId(id => id + 1);
    setExtent(initialExtent);
    setLevels(initialLevels);
    setVisible(initialVisibility);
  }

  return (
    <div className="library ftir fourier">
      <div className="library-shell">
        <InstrumentHeader guide running={running} onToggle={() => setRunning(value => !value)} onReset={reset} />
        <main>
          <WaveMixer key={scanId} running={running} pause={() => setRunning(false)} signal={signal} extent={extent}
            levels={levels} setLevels={setLevels} visible={visible} setVisible={setVisible} />
          <Spectrum signal={signal} extent={extent} setExtent={setExtent} />
          <details className="ftir-notes">
            <summary>How to read the waves</summary>
            <p>Drag across the waves to pause the scan. Each dot marks a value at the same optical path difference. Add the three values to get the dark trace below.</p>
            <p>Blue light has a shorter wavelength than red, so it completes more cycles over the same distance. At zero path difference, all three waves reach their maximum together.</p>
            <p>This example uses visible light so you can follow each colour. The FTIR simulator measures near-infrared light. Both use a fast Fourier transform (FFT) to recover the spectrum.</p>
          </details>
        </main>
      </div>
    </div>
  );
}
