import React from "react";
import { Link } from "react-router-dom";
import SimulationFrame from "@/components/SimulationFrame";
import Brand from "./library/Brand";
import "./library/library.css";
import "./hardware.css";

export default function HardwarePage({ title, page, allow }) {
  return (
    <div className="library hardware">
      <div className="library-shell">
        <header className="library-header">
          <Brand />
          <nav aria-label="Hardware navigation">
            <Link to="/">← Simulations</Link>
            <Link to="/?live">
              <svg aria-hidden="true" width="18" height="18" viewBox="0 0 24 24" fill="none"
                stroke="currentColor" strokeWidth="1.7" strokeLinecap="round" strokeLinejoin="round">
                <path d="M8 3v5m8-5v5M5 8h14v3a7 7 0 0 1-14 0zM12 18v4" />
              </svg>
              Live hardware
            </Link>
          </nav>
        </header>
        <main>
          <SimulationFrame title={title} src={`${import.meta.env.BASE_URL}${page}`} allow={allow} />
        </main>
      </div>
    </div>
  );
}
