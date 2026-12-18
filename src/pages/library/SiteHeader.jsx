import React from "react";
import { Link, useLocation } from "react-router-dom";
import "./library.css";

export default function SiteHeader({ children }) {
  const { pathname, search } = useLocation();
  const hardware = ["/rangefinder", "/microspectrometer"].includes(pathname)
    || (pathname === "/" && new URLSearchParams(search).has("live"));
  const equations = pathname === "/common-equations";

  return (
    <header className="site-header">
      <Link to="/" className="site-brand" aria-label="Photonic Simulations">
        Photonic <span>Simulations</span>
      </Link>
      <nav className="site-nav" aria-label="Main">
        <Link to="/" aria-current={!hardware && !equations ? (pathname === "/" ? "page" : "location") : undefined}>
          Simulations
        </Link>
        <Link to="/?live" aria-current={hardware ? (pathname === "/" ? "page" : "location") : undefined}>
          Live hardware
        </Link>
        <Link to="/common-equations" aria-current={equations ? "page" : undefined}>Common equations</Link>
      </nav>
      {children && <nav className="site-related" aria-label="Related simulations">{children}</nav>}
      <a className="site-source" href="https://github.com/Magicflyingcow/PhotonicSimulations"
        aria-label="Photonic Simulations on GitHub" title="View on GitHub">
        <svg aria-hidden="true" width="21" height="21" viewBox="0 0 24 24" fill="currentColor">
          <path d="M12 .7a11.6 11.6 0 0 0-3.67 22.61c.58.11.79-.25.79-.56v-2.17c-3.23.7-3.91-1.37-3.91-1.37-.53-1.34-1.29-1.7-1.29-1.7-1.05-.72.08-.71.08-.71 1.16.08 1.78 1.2 1.78 1.2 1.04 1.78 2.72 1.27 3.38.97.11-.75.41-1.27.74-1.56-2.57-.29-5.28-1.29-5.28-5.73 0-1.27.45-2.3 1.19-3.11-.12-.3-.51-1.48.11-3.07 0 0 .97-.31 3.19 1.19a11 11 0 0 1 5.8 0c2.22-1.5 3.19-1.19 3.19-1.19.62 1.59.23 2.77.11 3.07.74.81 1.19 1.84 1.19 3.11 0 4.45-2.71 5.43-5.29 5.72.41.36.79 1.07.79 2.15v3.2c0 .31.21.68.8.56A11.6 11.6 0 0 0 12 .7Z" />
        </svg>
        <span>GitHub</span>
      </a>
    </header>
  );
}
