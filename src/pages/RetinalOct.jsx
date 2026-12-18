import React, { useEffect, useMemo, useRef, useState } from "react";
import { Link, useSearchParams } from "react-router-dom";
import SiteHeader from "./library/SiteHeader";
import { Icon } from "./ftir/InstrumentHeader";
import { SweepControl } from "./oct/Sweep";
import Volume from "./oct/Volume";
import OpticalPath from "./oct/OpticalPath";
import { BScan, Signals } from "./oct/Displays";
import {
  advance, centre, changeSensor, columns, depthLimit, lineAt, maxPixels, minPixels, newScan,
  laserCentre, playbackSeconds, reprocess, resolutionUm, sensor, spectralPitch, sweptSource, sweepSamples, volumeSlices,
} from "./oct/model";
import "./oct/oct.css";

function PixelControl({ size, onChange }) {
  const [draft, setDraft] = useState(null);
  function commit() {
    if (draft !== null && draft !== "") {
      const value = Math.round(Number(draft));
      onChange(Math.max(minPixels, Math.min(maxPixels, value)));
    }
    setDraft(null);
  }
  return (
    <div className="oct-sensor">
      <label className="ftir-row">
        Sensor pixels
        <input type="number" min={minPixels} max={maxPixels} inputMode="numeric" value={draft ?? size}
          onChange={e => {
            const input = e.target;
            setDraft(input.value);
            if (input.validity.valid && input.value) onChange(input.valueAsNumber);
          }}
          onBlur={commit} onKeyDown={e => {
            if (e.key === "Enter") e.currentTarget.blur();
            if (e.key === "Escape") setDraft(null);
          }} />
      </label>
      <div className="oct-switch" role="group" aria-label="Pixel count presets">
        {[128, 256, 512, 1024, 2048].map(n => (
          <button key={n} aria-pressed={n === size} onClick={() => onChange(n)}>{n.toLocaleString("en-GB")}</button>
        ))}
      </div>
      <div className="ftir-row oct-sampling">
        <span>Fixed length · {spectralPitch(size).toFixed(3)} nm/px</span>
        <span>Depth limit {Math.round(depthLimit(size)).toLocaleString("en-GB")} µm</span>
      </div>
    </div>
  );
}

export default function RetinalOct() {
  const [params, setParams] = useSearchParams();
  const swept = params.get("source") === "swept";
  const sessions = useRef({});
  useEffect(() => { window.scrollTo(0, 0); }, []);
  function selectTab(next, focus = false) {
    setParams(next ? { source: "swept" } : {}, { preventScrollReset: true });
    if (focus) requestAnimationFrame(() => document.getElementById(next ? "oct-ss" : "oct-sd")?.focus());
  }
  return (
    <div className="library ftir oct">
      <div className="library-shell">
        <SiteHeader>
          <Link to="/ftir/fourier-insight"><Icon><path d="M2 5q5-2 10 1 5-3 10-1v14q-5-2-10 1-5-3-10-1zM12 6v14" /></Icon>Fourier guide</Link>
        </SiteHeader>
        <main>
          <div className="oct-tabs" role="tablist" aria-label="OCT method">
            {[false, true].map(ss => (
              <button key={String(ss)} id={ss ? "oct-ss" : "oct-sd"} role="tab" aria-selected={ss === swept}
                aria-controls="oct-instrument" tabIndex={ss === swept ? 0 : -1}
                onClick={() => { if (ss !== swept) selectTab(ss); }}
                onKeyDown={e => {
                  if (!["ArrowRight", "ArrowLeft", "Home", "End"].includes(e.key)) return;
                  e.preventDefault();
                  selectTab(e.key === "Home" ? false : e.key === "End" ? true : !ss, true);
                }}>
                {ss ? "Swept-source OCT" : "Spectral-domain OCT"}
              </button>
            ))}
          </div>
          <Instrument key={String(swept)} swept={swept} sessions={sessions} />
        </main>
      </div>
    </div>
  );
}

function Instrument({ swept, sessions }) {
  const saved = sessions.current[swept];
  const [rate, setRate] = useState(saved?.rate ?? (swept ? 100 : 70));
  const [scan, setScan] = useState(() => saved?.scan ?? newScan(rate, swept ? sweptSource() : sensor()));
  const [count, setCount] = useState(() => scan.lines.length);
  const [probe, setProbe] = useState(saved?.probe ?? null);
  const [cursor, setCursor] = useState(saved?.cursor ?? sweepSamples / 2);
  const [animateSweep, setAnimateSweep] = useState(() =>
    swept && (saved?.animateSweep ?? !window.matchMedia("(prefers-reduced-motion: reduce)").matches));
  const [pixel, setPixel] = useState(null);
  const [running, setRunning] = useState(() => saved?.running ?? !window.matchMedia("(prefers-reduced-motion: reduce)").matches);
  const dialog = useRef(null);
  const [enlarged, setEnlarged] = useState(false);
  const [heat, setHeat] = useState(saved?.heat ?? null);
  const [speeds, setSpeeds] = useState(saved?.speeds ?? { 1: 1, [volumeSlices]: 16 });
  const [pending, setPending] = useState(null);
  const [percent, setPercent] = useState(0);
  const volume = scan.slices > 1;
  const speed = speeds[scan.slices];
  const clock = useRef({ rate, speed });
  useEffect(() => { clock.current = { rate, speed }; }, [rate, speed]);
  // Only the selected instrument runs. Keep the inactive scan and its
  // controls available for side-by-side comparisons via the tabs.
  useEffect(() => {
    sessions.current[swept] = { scan, rate, speeds, probe, heat, running, cursor, animateSweep };
  }, [sessions, swept, scan, rate, speeds, probe, heat, running, cursor, animateSweep]);

  const index = probe ?? count - 1;
  const slice = Math.floor(index / columns);
  const offset = slice * columns;
  const selected = index - offset;
  const total = columns * scan.slices;
  const complete = count === total;
  const line = useMemo(() => lineAt(scan, index), [scan, index]);
  const camera = pending ?? scan.camera;

  useEffect(() => {
    if (!running || pending) return;
    let frame, last = performance.now();
    function tick(now) {
      const elapsed = Math.max(0, Math.min(now - last, 100));
      last = now;
      const n = advance(scan, elapsed, clock.current.rate, clock.current.speed);
      setCount(n);
      if (n === total) setRunning(false);
      else frame = requestAnimationFrame(tick);
    }
    frame = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(frame);
  }, [running, scan, total, pending]);

  // Rebuild large stacks in cancellable batches. Keep the last consistent
  // volume visible until all of its slices use the new optics.
  useEffect(() => {
    if (!pending) return;
    const target = { ...scan, lines: [], camera: pending };
    let frame;
    function batch() {
      const start = performance.now();
      do {
        reprocess(scan, target, target.lines.length + 8);
      } while (target.lines.length < scan.lines.length && performance.now() - start < 12);
      if (target.lines.length === scan.lines.length) {
        setScan(target);
        setPending(null);
      } else {
        setPercent(Math.floor(target.lines.length / scan.lines.length * 100));
        frame = requestAnimationFrame(batch);
      }
    }
    frame = requestAnimationFrame(batch);
    return () => cancelAnimationFrame(frame);
  }, [scan, pending]);

  function reset(run, slices = scan.slices) {
    setPending(null);
    setAnimateSweep(swept && run);
    setCursor(sweepSamples / 2);
    setScan(newScan(rate, camera, slices));
    setCount(1);
    setPixel(null);
    setProbe(null);
    setRunning(run);
  }
  function configure(size, bandwidth) {
    setPixel(null);
    if (size === scan.camera.size && bandwidth === scan.camera.bandwidth) {
      setPending(null);
    } else if (volume) {
      setPercent(0);
      setPending(swept ? sweptSource(bandwidth) : sensor(size, bandwidth));
    } else {
      setScan(changeSensor(scan, size, bandwidth));
    }
  }
  function inspectSample(i) {
    setAnimateSweep(false);
    setCursor(i);
  }
  function inspect(i) {
    setAnimateSweep(false);
    setRunning(false);
    setProbe(Math.min(count - 1, i));
  }
  function toggle() {
    if (complete) return reset(true);
    setProbe(null);
    setAnimateSweep(swept && !running);
    setRunning(!running);
  }
  function step() {
    setAnimateSweep(false);
    setRunning(false);
    setProbe(null);
    scan.position = count + 1;
    setCount(advance(scan, 0, rate));
  }
  function showOptics() {
    setEnlarged(true);
    dialog.current.showModal();
  }

  const optics = {
    fraction: selected / (columns - 1), line, running: running && !pending, pixel,
    laser: swept ? scan.camera : null, cursor,
  };
  return (
    <div id="oct-instrument" role="tabpanel" aria-labelledby={swept ? "oct-ss" : "oct-sd"}>
      <div className="ftir-heading ftir-row">
        <h1>Retinal OCT</h1>
        <div className="ftir-actions">
          <span role="status" className="ftir-status" data-live={running && !pending}>
            {pending ? "Updating" : running ? "Scanning" : probe !== null ? "Inspecting" : complete ? "Complete" : "Paused"}
          </span>
          <button className="ftir-play" disabled={!!pending} onClick={toggle}>
            <Icon><path d={running ? "M8 5v14M16 5v14" : "m6 4 13 8-13 8z"} strokeWidth="2.5" /></Icon>
            {running ? "Pause" : complete ? "Rescan" : "Run"}
          </button>
          <button disabled={complete || !!pending} onClick={step} title="Acquire one A-scan">Step</button>
          <button onClick={() => reset(false)}><Icon><path d="M3 11a9 9 0 1 1 2 7M3 4v7h7" /></Icon>Reset</button>
        </div>
      </div>
      <div className="oct-options">
        <div className="oct-switch" role="group" aria-label="Scan mode">
          {[1, volumeSlices].map(n => (
            <button key={n} aria-pressed={scan.slices === n}
              onClick={() => {
                if (scan.slices !== n) reset(!window.matchMedia("(prefers-reduced-motion: reduce)").matches, n);
              }}>
              {n === 1 ? "2D B-scan" : "3D volume"}
            </button>
          ))}
        </div>
        <label>{swept ? "Sweep span" : "SLD bandwidth"}
          <select value={camera.bandwidth} onChange={e => configure(camera.size, Number(e.target.value))}>
            {(swept ? [60, 80, 100, 110, 120] : [10, 20, 30, 40, 50, 60, 70, 80, 90, 100]).map(n => <option key={n} value={n}>{n} nm</option>)}
          </select>
        </label>
        <label>Playback
          <select value={speed} onChange={e => setSpeeds({ ...speeds, [scan.slices]: Number(e.target.value) })}>
            {[.25, .5, 1, 2, 4, 8, 16, 32].map(n => <option key={n} value={n}>{n}×</option>)}
          </select>
        </label>
      </div>
      {pending && <div className="oct-update">Rebuilding volume · {percent}%</div>}
      {volume && <progress className="oct-total" max={total} value={count} aria-label="Volume acquired" />}
      <div className="oct-grid" data-volume={volume} aria-busy={!!pending}>
        <section className="ftir-panel oct-bench">
          {volume ? (
            <Volume scan={scan} count={count} slice={slice} heat={heat ?? volume} showOptics={showOptics}
              selectSlice={i => inspect(i * columns + selected)} />
          ) : (
            <>
              <div className="oct-heading ftir-row">
                <h2>Optical path</h2>
                <div className="oct-key">
                  <span>Sample</span><span>Reference</span>
                  <button aria-label="Enlarge optical path" title="Enlarge optical path" onClick={showOptics}>
                    <Icon><path d="M3 9V3h6m6 0h6v6m0 6v6h-6m-6 0H3v-6" /></Icon>
                  </button>
                </div>
              </div>
              <div className="oct-diagram"><OpticalPath {...optics} /></div>
            </>
          )}
          <dl className="ftir-metrics">
            <div><dt>{swept ? "Laser centre" : "SLD centre"}</dt><dd>{swept ? laserCentre : centre} <span>nm</span></dd></div>
            <div><dt>{swept ? "Sweep span" : "SLD FWHM"}</dt><dd>{camera.bandwidth} <span>nm</span></dd></div>
            {swept
              ? <div><dt>Samples / sweep</dt><dd>{sweepSamples.toLocaleString("en-GB")}</dd></div>
              : <div><dt>Axial resolution</dt><dd>{resolutionUm(camera.bandwidth).toFixed(1)} <span>µm</span></dd></div>}
          </dl>
          {swept
            ? <SweepControl laser={scan.camera} line={line} cursor={cursor} setCursor={setCursor}
                playing={animateSweep && !pending} setPlaying={setAnimateSweep} />
            : <PixelControl size={camera.size} onChange={size => configure(size, camera.bandwidth)} />}
        </section>
        <section className="ftir-panel oct-retina">
          <BScan scan={scan} count={Math.min(columns, count - offset)} selected={selected} offset={offset}
            heat={heat ?? volume} setHeat={setHeat} inspect={column => inspect(offset + column)} />
          <div className="oct-speed">
            <label className="ftir-range" style={{ "--progress": (rate - 10) / 1.1 + "%" }}>
              {swept ? "Sweep rate" : "Scan speed"} <span className="ftir-value">{rate} kHz</span>
              <input type="range" min="10" max="120" step="5" value={rate} aria-label={swept ? "Sweep rate" : "Scan speed"}
                aria-valuetext={rate + " thousand A-scans per second"} onChange={e => setRate(e.target.valueAsNumber)} />
            </label>
            <div className="ftir-row">
              <span>{(total / rate).toFixed(2)} ms per {volume ? "volume" : "B-scan"}</span>
              <span>{playbackSeconds(rate, speed, scan.slices).toFixed(2)} s playback</span>
            </div>
          </div>
        </section>
        <Signals reference={scan.camera.reference} line={line} selected={selected} pixel={pixel} setPixel={setPixel}
          cursor={cursor} inspectSample={inspectSample} />
      </div>
      <details className="ftir-notes">
        <summary>How the retinal scan works</summary>
        {swept ? (
          <>
            <p>The swept laser moves through one wavelength at a time around 1,050 nm. One sweep gives one A-scan. Sweep detail slows one illustrative cycle to four seconds so you can inspect the selected A-scan independently of playback.</p>
            <p>A circulator routes the return from the source port of the 50:50 coupler to diode A. The other output feeds diode B. Their interference fringes have opposite signs. Subtraction suppresses the shared background while retaining the fringes.</p>
            <p>Select Diodes to compare the two currents. Drag across the plot or move the sweep slider to inspect a sample. The k-clock provides 1,024 evenly spaced wavenumbers. A Fourier transform of A − B reconstructs depth.</p>
            <p>This model assumes an ideal linear sweep in wavenumber, a Gaussian power envelope with a FWHM of 60% of the swept wavenumber range, matched diodes and a tissue index of 1.38. The image spans −80 to −45 dB with exaggerated depth.</p>
            <p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5516829/">Retinal swept-source OCT</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC10368043/">Laser sweep and k-clock</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC8539377/">Balanced detection</a></p>
          </>
        ) : (
          <>
            <p>In spectral-domain optical coherence tomography (OCT), a superluminescent diode (SLD) illuminates both arms of an interferometer. The reference mirror stays fixed as the scan mirror steers the beam across 6 mm of synthetic retina. The two reflections interfere at the fibre coupler.</p>
            <p>A grating spreads 770–930 nm across a fixed sensor length. Fewer pixels make each pixel wider, averaging more of the spectrum and reducing the depth range. Colours and moving dashes illustrate wavelength and travel direction. Hover over the spectrum to locate a pixel on the sensor.</p>
            <p>Subtracting the reference spectrum, resampling in wavenumber and taking a Fourier transform gives one depth profile (A-scan). Each new column extends the B-scan. Select an acquired column to pause and inspect it.</p>
            <p>SLD bandwidth is the full width at half maximum (FWHM). Wider spectra give finer ideal axial resolution. The spectrometer clips the tails of very broad spectra. Changing bandwidth simulates the same tissue again at the original line rates.</p>
            <p>Changing the pixel count reprocesses the same exposures. The shaded area falls beyond the nominal depth limit. Deeper reflections can appear at shallower depths through aliasing. The sensor diagram groups pixels for visibility.</p>
            <p>The model assumes weak backscatter, a Gaussian source and a tissue index of 1.38. The axial resolution is the ideal estimate, 0.44 λ₀² / (n Δλ). Depth is displayed from the matched reference position with exaggerated vertical scale. The image spans −80 to −45 dB.</p>
            <p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5119590/">850 nm retinal phantom study</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5480497/">OCT resolution</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC2968754/">Spectral processing</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3519436/">Pixel width and depth range</a></p>
          </>
        )}
        <p>3D mode stacks {volumeSlices} parallel B-scans, 0.25 mm apart. Drag to rotate, then move the slice slider to cut away the front of the volume. The orange outline marks the section shown in the B-scan. Switching modes starts a fresh acquisition.</p>
        <p>Faster acquisition shortens each exposure and increases relative shot noise. Scan speed changes affect new columns only. At 1× playback, one simulated millisecond takes one second. Playback changes only the viewing speed. Times assume a full scan at the selected rate, with no flyback time.</p>
      </details>
      <dialog ref={dialog} onClose={() => setEnlarged(false)} aria-label="Optical path detail" className="oct-dialog">
        <div className="oct-heading ftir-row">
          <h2>Optical path</h2>
          <button className="oct-detail" onClick={() => dialog.current.close()}>Close</button>
        </div>
        <div className="oct-diagram">{enlarged && <OpticalPath {...optics} />}</div>
      </dialog>
    </div>
  );
}
