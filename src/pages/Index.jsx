import React, { useEffect, useRef, useState } from "react";
import { Link, useSearchParams } from "react-router-dom";
import SiteHeader from "./library/SiteHeader";
import Figure from "./library/Figure";

const simulations = [
  { title: "FTIR Interferometer", topic: "Optics", path: "/ftir", keywords: "Michelson Fourier spectroscopy mirror" },
  { title: "PMT Oscilloscope", topic: "Detection", path: "/pmt", keywords: "photomultiplier pulse comparator" },
  { title: "Medical Imaging", topic: "Imaging", path: "/medical-imaging", keywords: "PET SPECT X-ray CT coincidence" },
  { title: "Retinal OCT", topic: "Imaging", path: "/oct", keywords: "spectral-domain swept-source swept source laser 1050 nm balanced detector optical coherence tomography retina eye ophthalmology SLD 850 nm spectrometer linear sensor A-scan B-scan" },
  { title: "NIRS Tissue Oximetry", topic: "Imaging", path: "/nirs", keywords: "near infrared spectroscopy blood tissue oxygenation haemoglobin hemoglobin pulse heart rate PPG photodiode LED handgrip diffuse reflectance scattering transmission forearm" },
  { title: "LCOS-SLM Playground", topic: "Optics", path: "/lcos-slm", keywords: "phase mask spatial light modulator diffraction" },
  { title: "Photon Counting SNR", topic: "Detection", path: "/pmt-photon-counting", keywords: "PMT module chemiluminescence signal noise" },
  { title: "Detector Comparison", topic: "Detection", path: "/detector-comparison", keywords: "reflectance lab laser scanning imaging detectors surface retina SLO chemiluminescence immunoassay CLIA PMT APD SPAD SiPM" },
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
        <SiteHeader />
        <main>
          <div className="library-hero">
            <div>
              {live ? (
                <>
                  <h1>Live hardware</h1>
                  <p>Connect a device in Chrome or Edge over HTTPS or localhost.</p>
                </>
              ) : (
                <>
                  <h1>Simulation library</h1>
                  <Search query={query} onChange={value => filter("q", value)} />
                </>
              )}
            </div>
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
                </div>
                <div className="library-caption">
                  <div>
                    <h2>{item.title}</h2>
                    {item.detail && <p>{item.detail}</p>}
                  </div>
                  <Icon size={21}><path d="m9 4 8 8-8 8" /></Icon>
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
