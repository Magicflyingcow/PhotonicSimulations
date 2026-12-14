import React from "react";
import { Link, useSearchParams } from "react-router-dom";
import SimulationFrame from "@/components/SimulationFrame";
import Brand from "./library/Brand";
import "./library/library.css";
import "./medical.css";

const tabs = [
  {
    id: "pet",
    label: "PET",
    title: "PET coincidence detection simulation",
    page: "pet_coincidence_sim.html",
  },
  {
    id: "spect",
    label: "SPECT",
    title: "SPECT gamma-camera simulation",
    page: "spect_imaging_sim.html",
  },
  {
    id: "ct",
    label: "X-ray CT",
    title: "X-ray CT attenuation and filtered backprojection simulation",
    page: "xray_ct_sim.html",
  },
];

export default function PetCoincidence() {
  const [params] = useSearchParams();
  const active = tabs.find(tab => tab.id === params.get("mode")) ?? tabs[0];

  return (
    <div className="library medical">
      <div className="library-shell">
        <header className="library-header">
          <Brand />
          <nav aria-label="Medical imaging">
            <Link to="/">
              <svg width="18" height="18" viewBox="0 0 20 20" fill="none" stroke="currentColor" strokeWidth="1.6" aria-hidden="true">
                <path d="M9 4L3 10l6 6M3 10h14" />
              </svg>
              <span><span className="medical-long">Simulation </span>library</span>
            </Link>
            {tabs.map(tab => (
              <Link key={tab.id} to={`?mode=${tab.id}`} aria-current={active === tab ? "page" : undefined}>
                {tab.label}
              </Link>
            ))}
          </nav>
        </header>
        <main>
          <SimulationFrame
            key={active.id}
            title={active.title}
            src={`${import.meta.env.BASE_URL}${active.page}`}
          />
        </main>
      </div>
    </div>
  );
}
