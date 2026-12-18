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
    </header>
  );
}
