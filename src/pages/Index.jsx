import React, { useEffect, useRef, useState } from "react";
import { Link, useSearchParams } from "react-router-dom";
import Prism from "./library/Prism";
import Figure from "./library/Figure";
import "./library/library.css";

const simulations = [
  { title: "FTIR Interferometer", topic: "Optics", path: "/ftir", keywords: "Michelson Fourier spectroscopy mirror" },
  { title: "PMT Oscilloscope", topic: "Detection", path: "/pmt", keywords: "photomultiplier pulse comparator" },
  { title: "Medical Imaging", topic: "Imaging", path: "/medical-imaging", keywords: "PET SPECT X-ray CT coincidence" },
  { title: "LCOS-SLM Playground", topic: "Optics", path: "/lcos-slm", keywords: "phase mask spatial light modulator diffraction" },
  { title: "Photon Counting SNR", topic: "Detection", path: "/pmt-photon-counting", keywords: "PMT module chemiluminescence signal noise" },
  { title: "Reflectance Lab", topic: "Imaging", path: "/reflectance-lab", keywords: "laser scanning detectors surface retina SLO" },
  { title: "Profile Sensor", topic: "Imaging", path: "/profile-sensor", keywords: "speckle projection" },
  { title: "Photon Counting Linearity", topic: "Detection", path: "/photon-counting-linearity", keywords: "PMT pulse pair resolution count rate" },
  { title: "Common Equations", topic: "Tools", path: "/common-equations", keywords: "converter QE quantum efficiency sensitivity" },
];

const hardware = [
  { title: "Microspectrometer", path: "/microspectrometer", detail: "C13016 / C12880MA · WebUSB" },
  { title: "Rangefinder Scene Mapper", path: "/rangefinder", detail: "LW20 · Web Serial" },
];

const topics = ["All", ...new Set(simulations.map(item => item.topic))];

function Icon({ children, size = 18 }) {
  return (
    <svg aria-hidden="true" width={size} height={size} viewBox="0 0 24 24"
      fill="none" stroke="currentColor" strokeWidth="1.75" strokeLinecap="round" strokeLinejoin="round">
      {children}
    </svg>
  );
}

function Header({ live }) {
  return (
    <header className="library-header">
      <Link to="/" className="library-brand">
        <svg width="36" height="36" viewBox="0 0 36 36" fill="none" stroke="currentColor" aria-hidden="true">
          <circle cx="18" cy="18" r="17" strokeWidth="1.4" />
          {[-4, 0, 4].map(y => <path key={y} d="M5 18C11 18 11 5 18 18S25 18 31 18" transform={`translate(0 ${y})`} strokeWidth="1.6" />)}
        </svg>
        Photonic Simulations
      </Link>
      <nav aria-label="Library sections">
        <Link to="/" aria-current={!live ? "page" : undefined}>Simulations</Link>
        <Link to="/?live" aria-current={live ? "page" : undefined}>
          <Icon><path d="M8 3v5m8-5v5M5 8h14v3a7 7 0 0 1-14 0zM12 18v4" /></Icon>
          Live hardware
        </Link>
      </nav>
      <a className="library-source" href="https://github.com/Magicflyingcow/PhotonicSimulations"
        aria-label="Photonic Simulations on GitHub" title="View on GitHub">
        <svg aria-hidden="true" width="21" height="21" viewBox="0 0 24 24" fill="currentColor">
          <path d="M12 .7a11.6 11.6 0 0 0-3.67 22.61c.58.11.79-.25.79-.56v-2.17c-3.23.7-3.91-1.37-3.91-1.37-.53-1.34-1.29-1.7-1.29-1.7-1.05-.72.08-.71.08-.71 1.16.08 1.78 1.2 1.78 1.2 1.04 1.78 2.72 1.27 3.38.97.11-.75.41-1.27.74-1.56-2.57-.29-5.28-1.29-5.28-5.73 0-1.27.45-2.3 1.19-3.11-.12-.3-.51-1.48.11-3.07 0 0 .97-.31 3.19 1.19a11 11 0 0 1 5.8 0c2.22-1.5 3.19-1.19 3.19-1.19.62 1.59.23 2.77.11 3.07.74.81 1.19 1.84 1.19 3.11 0 4.45-2.71 5.43-5.29 5.72.41.36.79 1.07.79 2.15v3.2c0 .31.21.68.8.56A11.6 11.6 0 0 0 12 .7Z" />
        </svg>
      </a>
    </header>
  );
}

function Search({ query, onChange }) {
  const input = useRef(null);
  useEffect(() => {
    function focusSearch(event) {
      if (event.key === "/" && !event.ctrlKey && !event.metaKey && !event.altKey && event.target !== input.current) {
        event.preventDefault();
        input.current.focus();
      }
    }
    window.addEventListener("keydown", focusSearch);
    return () => window.removeEventListener("keydown", focusSearch);
  }, []);

  return (
    <label className="library-search">
      <Icon size={20}><circle cx="10.5" cy="10.5" r="7" /><path d="m16 16 5 5" /></Icon>
      <input ref={input} type="search" value={query} placeholder="Search simulations" aria-label="Search simulations"
        onChange={event => onChange(event.target.value)} aria-keyshortcuts="/" />
      {!query && <kbd aria-hidden="true">/</kbd>}
    </label>
  );
}

export default function IndexPage() {
  const [params, setParams] = useSearchParams();
  const live = params.has("live");
  const topic = topics.includes(params.get("topic")) ? params.get("topic") : "All";
  const query = params.get("q") || "";
  const [list, setList] = useState(false);
  const items = live ? hardware : simulations.filter(item =>
    (topic === "All" || item.topic === topic) &&
    `${item.title} ${item.topic} ${item.keywords}`.toLowerCase().includes(query.trim().toLowerCase())
  );

  function filter(key, value) {
    const next = new URLSearchParams(params);
    if (value) next.set(key, value);
    else next.delete(key);
    setParams(next, { replace: true });
  }

  return (
    <div className="library">
      <div className="library-shell">
        <Header live={live} />
        <main>
          <div className="library-hero">
            <div>
              {live ? (
                <>
                  <h1>Live <em>hardware</em></h1>
                  <p>Connect a device in Chrome or Edge over HTTPS or localhost.</p>
                </>
              ) : (
                <>
                  <h1>Simulation <em>library</em></h1>
                  <Search query={query} onChange={value => filter("q", value)} />
                </>
              )}
            </div>
            <Prism />
          </div>
          {!live && (
            <div className="library-toolbar">
              <div className="library-topics" role="group" aria-label="Filter by topic">
                {topics.map(name => (
                  <button key={name} type="button" aria-pressed={topic === name}
                    onClick={() => filter("topic", name === "All" ? "" : name)}>{name}</button>
                ))}
              </div>
              <div className="library-layout" role="group" aria-label="Layout">
                <button type="button" aria-label="Grid view" title="Grid view" aria-pressed={!list} onClick={() => setList(false)}>
                  <Icon><path d="M3 3h7v7H3zm11 0h7v7h-7zM3 14h7v7H3zm11 0h7v7h-7z" /></Icon>
                </button>
                <button type="button" aria-label="List view" title="List view" aria-pressed={list} onClick={() => setList(true)}>
                  <Icon><path d="M8 5h13M8 12h13M8 19h13M3 5h.5M3 12h.5M3 19h.5" /></Icon>
                </button>
              </div>
            </div>
          )}
          <p className="sr-only" role="status">{items.length} {live ? "hardware demos" : "simulations"}</p>
          <div className={`library-results ${list && !live ? "is-list" : ""} ${live ? "is-live" : ""}`}>
            {items.map(item => (
              <Link className="library-card" key={item.path} to={item.path}>
                <div className="library-art" aria-hidden="true">
                  <Figure path={item.path} />
                  {!live && <span>Fig. 0{simulations.indexOf(item) + 1}</span>}
                </div>
                <div className="library-caption">
                  <div>
                    <h2>{item.title}</h2>
                    {item.detail && <p>{item.detail}</p>}
                  </div>
                  <Icon size={21}><path d="M5 19 19 5M6 5h13v13" /></Icon>
                </div>
              </Link>
            ))}
          </div>
          {!items.length && (
            <div className="library-empty">
              <h2>No matching simulations</h2>
              <button type="button" onClick={() => setParams({}, { replace: true })}>Clear filters</button>
            </div>
          )}
        </main>
      </div>
    </div>
  );
}
