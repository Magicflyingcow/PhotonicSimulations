import React from "react";
import { Link, useSearchParams } from "react-router-dom";
import SimulationFrame from "@/components/SimulationFrame";
import SiteHeader from "./library/SiteHeader";
import "./comparison.css";

export default function DetectorComparison() {
  const [params] = useSearchParams();
  const assay = params.get("app") === "assay";
  const page = assay ? "immunoassay.html" : "reflectance-lab.html";

  return (
    <div className="library comparison-page">
      <div className="library-shell">
        <SiteHeader>
          <Link to="/pmt-photon-counting">Photon Counting SNR</Link>
        </SiteHeader>
        <main>
          <div className="comparison-title">
            <h1>Detector <em>comparison</em></h1>
            <nav aria-label="Application">
              <Link to="?app=laser" aria-current={!assay ? "page" : undefined}>
                <svg aria-hidden="true" viewBox="0 0 24 24"><path d="m3 4 9 12 9-12M2 20h20"/><circle cx="12" cy="16" r="2"/></svg>
                Laser scanning
              </Link>
              <Link to="?app=assay" aria-current={assay ? "page" : undefined}>
                <svg aria-hidden="true" viewBox="0 0 24 24"><path d="M6 3h12M8 3v14a4 4 0 0 0 8 0V3M8 11h8"/></svg>
                Immunoassay
              </Link>
            </nav>
          </div>
          <SimulationFrame key={page} src={`${import.meta.env.BASE_URL}${page}`}
            title={assay ? "Chemiluminescence immunoassay" : "Laser scanning"} />
        </main>
      </div>
    </div>
  );
}
