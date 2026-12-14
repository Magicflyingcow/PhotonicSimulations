import React from "react";
import { photonTravel, transit } from "./model";

// The same points define the guide lines and electron positions.
const stages = [[160, 115], [221, 76], [277, 153], [333, 76], [389, 153], [445, 76], [501, 153], [559, 115]];
const segments = stages.slice(1).map(([x, y], i) => {
  const [x0, y0] = stages[i];
  const cx = (x0 + x) / 2 + (i % 2 ? 22 : -22);
  const cy = (y0 + y) / 2;
  return { x, y, x0, y0, cx, cy };
});

const GlassTube = React.memo(function GlassTube() {
  return (
    <g fill="none" stroke="#574534" strokeWidth="1.45" strokeLinejoin="round">
      <defs>
        <linearGradient id="pmt-glass" x2="0" y2="1">
          <stop stopColor="#a2bcb2" /><stop offset=".15" stopColor="#faf9e8" />
          <stop offset=".48" stopColor="#fffdf5" /><stop offset=".85" stopColor="#d8e5db" />
          <stop offset="1" stopColor="#92b1a6" />
        </linearGradient>
        <linearGradient id="pmt-brass" x2="0" y2="1">
          <stop stopColor="#886044" /><stop offset=".24" stopColor="#ffe4ad" />
          <stop offset=".54" stopColor="#d6a465" /><stop offset="1" stopColor="#745039" />
        </linearGradient>
        <pattern id="pmt-hatch" width="4" height="4" patternTransform="rotate(35)" patternUnits="userSpaceOnUse">
          <path d="M0 0v4" stroke="#533a28" strokeWidth="1" />
        </pattern>
      </defs>
      <ellipse cx="390" cy="192" rx="227" ry="6" fill="#694726" opacity=".08" stroke="none" />
      {[65, 90, 115, 140, 165].map(y => (
        <g key={y} transform={`translate(625 ${y})`}>
          <rect y="-4" width="45" height="8" rx="3" fill="url(#pmt-brass)" />
          <path d="M30-4v8m3-8v8m3-8v8" strokeWidth=".7" />
        </g>
      ))}
      <path d="M600 47H197Q143 47 143 96v38q0 49 54 49h403Z" fill="url(#pmt-glass)" strokeWidth="2" />
      <path d="M592 53H197Q150 53 150 96v38q0 43 47 43h395Z" stroke="#759187" />
      <path d="M176 62q11-5 26-5h364M197 173h369" stroke="#fff" strokeWidth="3" />
      <path d="M160 72q-9 44 0 86l9 9q-10-53 0-104Z" fill="#376e68" />
      <path d="M164 75q-8 40 0 80" stroke="#b2e5d6" />
      <path d="M565 115h40" strokeWidth="5" />
      <rect x="559" y="83" width="10" height="64" rx="2" fill="url(#pmt-brass)" />
      {stages.slice(1, -1).map(([x, y], i) => (
        <g key={x} transform={`translate(${x} ${y}) scale(1 ${i % 2 ? -1 : 1})`}>
          <path d="M-4-7v-16h8v16" fill="#785741" />
          <path d="M-22 10q22-22 44 0v-9q-22-22-44 0Z" fill="url(#pmt-brass)" />
          <path d="M-19 4q19-18 38 0" stroke="#ffe8be" />
        </g>
      ))}
      <rect x="586" y="43" width="53" height="144" rx="5" fill="url(#pmt-brass)" />
      <rect x="591" y="43" width="43" height="144" fill="url(#pmt-hatch)" />
      {[579, 600, 625].map(x => <rect key={x} x={x} width="9" y="40" height="150" rx="2" fill="url(#pmt-brass)" />)}
      <g stroke="#327e75" strokeDasharray="3 4" opacity=".7">
        {segments.map(s => <path key={s.x} d={`M${s.x0} ${s.y0} Q${s.cx} ${s.cy} ${s.x} ${s.y}`} />)}
      </g>
      {[0, 1, 2].map(i => (
        <path key={i} d="M25 0q8-16 16 0t16 0 16 0 16 0 16 0 16 0 16 0"
          transform={`translate(0 ${88 + i * 27})`} stroke="#b26030" opacity=".72" />
      ))}
      <path d="M159 71l-30-42h-27M335 75l35-46h26M565 84l-30-55h-16" strokeWidth="1" />
      <g textAnchor="middle" fill="#493e32" stroke="none" className="pmt-labels">
        <text x="92" y="21">Photocathode</text>
        <text x="390" y="21">Dynodes</text>
        <text x="512" y="21">Anode</text>
        <text x="79" y="162">Photons</text>
      </g>
    </g>
  );
});

function Particle({ track, time }) {
  const age = time - track.time;
  if (!track.dark && age < photonTravel) {
    const x = 25 + 132 * age / photonTravel;
    const y = 88 + (Math.floor(track.time * 100) % 3) * 27 - 8 * Math.sin((x - 25) * Math.PI / 16);
    return (
      <g transform={`translate(${x} ${y})`}>
        <circle r="10" fill="#e08b2f" opacity=".22" />
        <circle r="4.5" fill="#ee9421" stroke="#9a4d27" />
      </g>
    );
  }
  if (!track.detected) return null;
  const progress = 1 - (track.arrival - time) / transit;
  if (progress >= 1) {
    return <circle cx="563" cy="115" r="15" fill="#da7031" opacity={.65 * (1 - (time - track.arrival) / .06)} />;
  }
  const phase = Math.max(0, progress * segments.length);
  const i = Math.floor(phase);
  const { x, y, cx, cy, x0, y0 } = segments[i];
  const t = phase - i;
  const q = 1 - t;
  const count = i + 1;
  return (
    <g transform={`translate(${q*q*x0 + 2*q*t*cx + t*t*x} ${q*q*y0 + 2*q*t*cy + t*t*y})`}
      fill={track.dark ? "#b34830" : "#147666"} stroke="#fffdf8" strokeWidth=".8">
      {Array.from({ length: count }, (_, j) => (
        <circle key={j} cx={(j - i / 2) * 5.5} cy={(j % 2) * 5 - 2} r="3.5" />
      ))}
    </g>
  );
}

export default function Tube({ tracks, time }) {
  return (
    <section className="ftir-panel pmt-tube">
      <div className="pmt-illustration">
        <svg viewBox="0 0 700 210" role="img" aria-label="Photons reaching the photocathode produce electrons that multiply at the dynodes and reach the anode">
          <GlassTube />
          {tracks.map(track => <Particle key={track.time} track={track} time={time} />)}
        </svg>
      </div>
      <div className="pmt-explanation">
        <h2>Inside the tube</h2>
        <p>A photon can release an electron at the photocathode. Each dynode multiplies the electrons until they reach the anode and produce a voltage pulse.</p>
        <div className="pmt-key">
          <span>Photoelectrons</span>
          <span>Dark counts</span>
        </div>
      </div>
    </section>
  );
}
