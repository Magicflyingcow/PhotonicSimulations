import React from "react";
import SimulationFrame from "@/components/SimulationFrame";
import SiteHeader from "./library/SiteHeader";

export default function HardwarePage({ title, page, allow }) {
  return (
    <div className="library hardware">
      <div className="library-shell">
        <SiteHeader />
        <main>
          <SimulationFrame title={title} src={`${import.meta.env.BASE_URL}${page}`} allow={allow} />
        </main>
      </div>
    </div>
  );
}
