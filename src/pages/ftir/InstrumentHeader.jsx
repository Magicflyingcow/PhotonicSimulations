import React from "react";
import { Link } from "react-router-dom";
import Brand from "../library/Brand";
import "../library/library.css";
import "./ftir.css";

export function Icon({ children }) {
  return (
    <svg aria-hidden="true" width="18" height="18" viewBox="0 0 24 24"
      fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round">
      {children}
    </svg>
  );
}

export default function InstrumentHeader({
  guide = false, running, stationary = false, onToggle, onReset,
  title, related, activity = "Scanning", resetLabel,
}) {
  return (
    <>
      <header className="library-header">
        <Brand />
        <nav aria-label="Simulator navigation">
          <Link to="/"><Icon><path d="M20 12H4m7-7-7 7 7 7" /></Icon>Simulation library</Link>
          {related ?? (guide ? (
            <Link to="/ftir" aria-label="← Back to FTIR simulator">
              <Icon><path d="M2 12h4l3-8 6 16 3-8h4" /></Icon>FTIR simulator
            </Link>
          ) : (
            <Link to="/ftir/fourier-insight">
              <Icon><path d="M12 6Q8 3 2 5v14q6-2 10 1 4-3 10-1V5q-6-2-10 1v14" /></Icon>Fourier guide
            </Link>
          ))}
        </nav>
      </header>
      <div className="ftir-heading ftir-row">
        <h1>{title ?? (guide ? <>Fourier <em>transform</em></> : <>FTIR <em>Interferometer</em></>)}</h1>
        <div className="ftir-actions">
          <span className="ftir-status" data-live={running && !stationary}>
            {!running ? "Paused" : stationary ? "Stationary" : activity}
          </span>
          <button type="button" className="ftir-play" onClick={onToggle}>
            {running ? <><Icon><path d="M8 5v14M16 5v14" strokeWidth="3" /></Icon>Pause</>
              : <><Icon><path d="m6 4 13 8-13 8z" fill="currentColor" /></Icon>Run</>}
          </button>
          <button type="button" title={resetLabel ?? (guide ? "Restore the three waves and scan range" : "Restart scan with current settings")} onClick={onReset}>
            <Icon><path d="M3 11a9 9 0 1 1 2 7M3 4v7h7" /></Icon>Reset
          </button>
        </div>
      </div>
    </>
  );
}
