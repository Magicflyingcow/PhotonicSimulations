import React from "react";
import { Link } from "react-router-dom";

export default function Brand() {
  return (
    <Link to="/" className="library-brand">
      <svg width="36" height="36" viewBox="0 0 36 36" fill="none" stroke="currentColor" aria-hidden="true">
        <circle cx="18" cy="18" r="17" strokeWidth="1.4" />
        {[-4, 0, 4].map(y => <path key={y} d="M5 18C11 18 11 5 18 18S25 18 31 18" transform={`translate(0 ${y})`} strokeWidth="1.6" />)}
      </svg>
      Photonic Simulations
    </Link>
  );
}
