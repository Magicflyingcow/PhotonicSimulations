import React from "react";
import { Link, useSearchParams } from "react-router-dom";
import SimulationFrame from "@/components/SimulationFrame";
import SiteHeader from "./library/SiteHeader";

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
        <SiteHeader>
          {tabs.map(tab => (
            <Link key={tab.id} to={`?mode=${tab.id}`} aria-current={active === tab ? "page" : undefined}>
              {tab.label}
            </Link>
          ))}
        </SiteHeader>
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
