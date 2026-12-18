import React, { useEffect, useRef, useState } from "react";
import { Link } from "react-router-dom";
import SiteHeader from "./library/SiteHeader";
import { Icon } from "./ftir/InstrumentHeader";
import OpticalPath from "./oct/OpticalPath";
import { BScan, Signals } from "./oct/Displays";
import { acquire, advance, bandwidth, centre, columns, resolutionUm, slowdown } from "./oct/model";
import "./oct/oct.css";

function newScan(rate) {
  return { lines: [acquire(0, rate)], position: 1 };
}

export default function RetinalOct() {
  const [rate, setRate] = useState(70);
  const [scan, setScan] = useState(() => newScan(rate));
  const [count, setCount] = useState(1);
  const [probe, setProbe] = useState(null);
  const [pixel, setPixel] = useState(null);
  const [running, setRunning] = useState(() => !window.matchMedia("(prefers-reduced-motion: reduce)").matches);
  const dialog = useRef(null);
  const [enlarged, setEnlarged] = useState(false);
  const currentRate = useRef(rate);
  useEffect(() => { currentRate.current = rate; }, [rate]);
  useEffect(() => { window.scrollTo(0, 0); }, []);

  const selected = probe ?? count - 1;
  const complete = count === columns;
  const line = scan.lines[selected];

  useEffect(() => {
    if (!running) return;
    let frame, last = performance.now();
    function tick(now) {
      const elapsed = Math.max(0, Math.min(now - last, 100));
      last = now;
      const n = advance(scan, elapsed, currentRate.current);
      setCount(n);
      if (n === columns) setRunning(false);
      else frame = requestAnimationFrame(tick);
    }
    frame = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(frame);
  }, [running, scan]);

  function reset(run) {
    setScan(newScan(rate));
    setCount(1);
    setProbe(null);
    setRunning(run);
  }
  function inspect(column) {
    setRunning(false);
    setProbe(column);
  }
  function toggle() {
    if (complete) return reset(true);
    setProbe(null);
    setRunning(!running);
  }
  function step() {
    setRunning(false);
    setProbe(null);
    scan.position = count + 1;
    setCount(advance(scan, 0, rate));
  }

  const optics = { fraction: selected / (columns - 1), raw: line.raw, running, pixel };
  return (
    <div className="library ftir oct">
      <div className="library-shell">
        <SiteHeader>
          <Link to="/ftir/fourier-insight"><Icon><path d="M2 5q5-2 10 1 5-3 10-1v14q-5-2-10 1-5-3-10-1zM12 6v14" /></Icon>Fourier guide</Link>
        </SiteHeader>
        <main>
          <div className="ftir-heading ftir-row">
            <h1>Spectral-domain OCT</h1>
            <div className="ftir-actions">
              <span role="status" className="ftir-status" data-live={running}>
                {running ? "Scanning" : probe !== null ? "Inspecting" : complete ? "Complete" : "Paused"}
              </span>
              <button className="ftir-play" onClick={toggle}>
                <Icon><path d={running ? "M8 5v14M16 5v14" : "m6 4 13 8-13 8z"} strokeWidth="2.5" /></Icon>
                {running ? "Pause" : complete ? "Rescan" : "Run"}
              </button>
              <button disabled={complete} onClick={step} title="Acquire one A-scan">Step</button>
              <button onClick={() => reset(false)}><Icon><path d="M3 11a9 9 0 1 1 2 7M3 4v7h7" /></Icon>Reset</button>
            </div>
          </div>
          <div className="oct-grid">
            <section className="ftir-panel oct-bench">
              <div className="oct-heading ftir-row">
                <h2>Optical path</h2>
                <div className="oct-key">
                  <span>Sample</span><span>Reference</span>
                  <button aria-label="Enlarge optical path" title="Enlarge optical path" onClick={() => { setEnlarged(true); dialog.current.showModal(); }}>
                    <Icon><path d="M3 9V3h6m6 0h6v6m0 6v6h-6m-6 0H3v-6" /></Icon>
                  </button>
                </div>
              </div>
              <div className="oct-diagram"><OpticalPath {...optics} /></div>
              <dl className="ftir-metrics">
                <div><dt>SLD centre</dt><dd>{centre} <span>nm</span></dd></div>
                <div><dt>Bandwidth</dt><dd>{bandwidth} <span>nm</span></dd></div>
                <div><dt>Axial resolution</dt><dd>{resolutionUm.toFixed(1)} <span>µm</span></dd></div>
              </dl>
            </section>
            <section className="ftir-panel oct-retina">
              <BScan scan={scan} count={count} selected={selected} inspect={inspect} />
              <div className="oct-speed">
                <label className="ftir-range" style={{ "--progress": (rate - 10) / 1.1 + "%" }}>
                  Scan speed <span className="ftir-value">{rate} kHz</span>
                  <input type="range" min="10" max="120" step="5" value={rate} aria-label="Scan speed"
                    aria-valuetext={rate + " thousand A-scans per second"} onChange={e => setRate(e.target.valueAsNumber)} />
                </label>
                <div className="ftir-row">
                  <span>{(columns / rate).toFixed(2)} ms per B-scan</span>
                  <span>{(columns / rate * slowdown / 1000).toFixed(2)} s playback</span>
                </div>
              </div>
            </section>
            <Signals line={line} selected={selected} pixel={pixel} setPixel={setPixel} />
          </div>
          <details className="ftir-notes">
            <summary>How the retinal scan works</summary>
            <p>In spectral-domain optical coherence tomography (OCT), a superluminescent diode (SLD) illuminates both arms of an interferometer. The reference mirror stays fixed as the scan mirror steers the beam across 6 mm of synthetic retina. The two reflections interfere at the fibre coupler.</p>
            <p>A grating spreads the near-infrared light across 2,048 sensor pixels. Colours and moving dashes illustrate wavelength and travel direction. Hover over the spectrum to locate a pixel on the sensor.</p>
            <p>Subtracting the reference spectrum, resampling in wavenumber and taking a Fourier transform gives one depth profile (A-scan). Each new column extends the B-scan. Select an acquired column to pause and inspect it.</p>
            <p>Faster acquisition shortens each exposure and increases relative shot noise. Speed changes affect new columns only. Playback is slowed by a factor of {slowdown.toLocaleString("en-GB")}. Times assume a full scan at the selected rate, with no flyback time.</p>
            <p>The model assumes weak backscatter, a Gaussian source and a tissue index of 1.38. The axial resolution is the ideal estimate, 0.44 λ₀² / (n Δλ). Depth is displayed from the matched reference position with exaggerated vertical scale. The image spans −80 to −45 dB.</p>
            <p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5119590/">850 nm retinal phantom study</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5480497/">OCT resolution</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC2968754/">Spectral processing</a></p>
          </details>
        </main>
        <dialog ref={dialog} onClose={() => setEnlarged(false)} aria-label="Optical path detail" className="oct-dialog">
          <div className="oct-heading ftir-row">
            <h2>Optical path</h2>
            <button className="oct-detail" onClick={() => dialog.current.close()}>Close</button>
          </div>
          <div className="oct-diagram">{enlarged && <OpticalPath {...optics} />}</div>
        </dialog>
      </div>
    </div>
  );
}
