import React from "react";

function Beam({ path, color, detailed, strength = 1 }) {
  return (
    <g stroke={color} opacity={strength}>
      {detailed && <path d={path} strokeWidth="5" opacity=".15" />}
      <path d={path} strokeWidth="2" />
      {detailed && <path className="ftir-photons" d={path} stroke="#fffce4" strokeWidth=".95" />}
    </g>
  );
}

export default function Optics({
  detailed = false, offset = 0, showIR = true, showReference = true,
  irLevel = 1, referenceLevel = 1,
}) {
  // Hamamatsu FTIR engine, optical system (KACC0016E, p. 2).
  const reference = "#087e84";
  const measurement = "#c33721";
  const face = 136 + offset;
  return (
    <g transform="translate(11 0)" stroke="#563e30" strokeWidth="1.1" fill="none" strokeLinejoin="round">
      <defs>
        <linearGradient id="ftir-glass" x2=".4" y2="1">
          <stop stopColor="#6f9fa7" />
          <stop offset=".5" stopColor="#e5f1e8" />
          <stop offset="1" stopColor="#94b9bf" />
        </linearGradient>
        <linearGradient id="ftir-metal" x2="0" y2="1">
          <stop stopColor="#866143" />
          <stop offset=".35" stopColor="#fff3d4" />
          <stop offset=".7" stopColor="#cbac81" />
          <stop offset="1" stopColor="#805d44" />
        </linearGradient>
        {detailed && [reference, measurement].map((color, i) => (
          <radialGradient key={color} id={`ftir-glow-${i}`}>
            <stop stopColor="#fffad0" />
            <stop offset=".4" stopColor={color} stopOpacity=".6" />
            <stop offset="1" stopColor={color} stopOpacity="0" />
          </radialGradient>
        ))}
        <pattern id="ftir-contacts" width="5" height="5" patternUnits="userSpaceOnUse">
          <path d="M1 0v5" stroke="#dfb77e" strokeWidth="2.4" />
        </pattern>
      </defs>

      {/* Magnified MEMS die and its connection to the moving mirror. */}
      <path d="M108 125h19l12 12h24" strokeDasharray="3 3" />
      <g transform={`translate(80 124) rotate(-29) skewX(10) scale(1 .78) scale(${detailed ? .92 : 1})`}>
        <rect x="-44" y="-29" width="88" height="66" rx="3" fill="#77543e" />
        <rect x="-44" y="-33" width="88" height="66" rx="3" fill="url(#ftir-metal)" />
        <rect x="-39" y="-28" width="78" height="56" fill="#403933" />
        <rect x="-35" y="-24" width="70" height="48" fill="url(#ftir-contacts)" stroke="none" />
        <rect x="-37" y="-18" width="74" height="36" fill="#514940" stroke="#edd4a3" />
        {[-1, 1].map(side => (
          <g key={side} transform={`scale(${side} 1)`} stroke="#d1b181">
            <rect x="14" y="-13" width="18" height="26" rx="2" fill="#292727" />
            <path d="M10 0h17M16-10v20M20-10v20M24-10v20" strokeWidth="1.6" />
          </g>
        ))}
        <circle r="13" fill="#302e2f" stroke="#ddc59f" />
        <circle r="9.5" fill="url(#ftir-glass)" stroke="#ffefc9" />
        <path d="M-6 4 4-6M-2 6 6-2" stroke="#fffdf8" strokeWidth="1.7" />
      </g>

      {/* VCSEL, Si photodiode and InGaAs photodiode, from left to right. */}
      {[100, 160, 220].map((x, i) => (
        <g key={x} transform={`translate(${x} 0)`}>
          <path d="M-8 9v8M0 9v8M8 9v8" strokeWidth="2" />
          <rect x="-14" y="14" width="28" height="10" fill="url(#ftir-metal)" />
          <rect x="-17" y="22" width="34" height="4" rx="1" fill="#896951" />
          <path d="M-11 26a11 8 0 0 0 22 0Z" fill="url(#ftir-glass)" />
          <path d="M-8 28q2 4 7 4" stroke="white" />
          <rect x="-5" y="16" width="10" height="4" rx="1" stroke="none" fill={i === 2 ? measurement : reference} />
          {detailed && (i === 2 ? showIR : showReference) && (
            <circle cy="18" r="12" stroke="none" fill={`url(#ftir-glow-${i === 2 ? 1 : 0})`}
              opacity={[1, referenceLevel, irLevel][i]} />
          )}
          <g transform="translate(0 57) rotate(45)">
            <rect x="-22" y="-2.5" width="44" height="5" fill="url(#ftir-glass)" />
            <path d="M-21 1h42" stroke="#fbfff7" />
          </g>
        </g>
      ))}

      {/* Trapezoid beam splitter, input lens and glass compensator. */}
      <path d="M158 112 192 78h43v34Z" fill="url(#ftir-glass)" />
      <path d="M175 95h60M201 112l34-34" />
      <path d="M164 110l30-30h35M204 111l29-29" stroke="#fffdf8" />
      <g transform="translate(262 95) rotate(90)">
        <path d="M-14 0h28A14 10 0 0 1-14 0Z" fill="url(#ftir-glass)" />
        <path d="M-10 2q3 6 11 6" stroke="white" />
        <path d="M-18-5h6V5h-6zM12-5h6V5h-6z" fill="url(#ftir-metal)" />
      </g>
      <path d="M150 139h15v13h21v-13h54v25h-90Z" fill="url(#ftir-glass)" />
      <path d="M152 161h85M189 150v-9h46" stroke="#fffdf8" />
      <path d="M150 132h14v7h-14zM187 132h12v7h-12zM228 132h12v7h-12z" fill="url(#ftir-metal)" />
      <g transform={`translate(0 ${offset})`}>
        <path d="M165 136h21v4h-21z" fill="url(#ftir-metal)" />
        {detailed && <path d="M165 136h21" stroke="#452f25" strokeWidth="1.7" />}
      </g>
      <path d="M150 164h90" strokeWidth="3" />
      <path d="M156 116v12m-3-9 3-3 3 3m-6 6 3 3 3-3" />

      {/* Separate the shared paths slightly so both beams remain visible. */}
      <g strokeLinecap="round">
        {showReference && (
          <>
            <Beam detailed={detailed} path="M100 34v23h117v106" color={reference} />
            <Beam detailed={detailed} path={`M217 93h-44V${face}`} color={reference} />
            <Beam detailed={detailed} path="M160 57V34" color={reference} strength={referenceLevel} />
            <path d="M96 41h8l-4 8zM156 47h8l-4-8zM127 53v8l8-4z" fill={reference} stroke="none" />
          </>
        )}
        {showIR && (
          <>
            <Beam detailed={detailed} path={`M306 97H177V${face}`} color={measurement} />
            <Beam detailed={detailed} path="M221 97v66" color={measurement} />
            <Beam detailed={detailed} path="M221 97V34" color={measurement} strength={irLevel} />
            <path d="M217 47h8l-4-8zM283 91v12l-12-6z" fill={measurement} stroke="none" />
          </>
        )}
      </g>
      {detailed && (
        <g className="ftir-labels" stroke="none" fill="#493d32" textAnchor="middle">
          <text x="100" y="2">VCSEL</text>
          <text x="160" y="2">Si PD</text>
          <text x="220" y="2">InGaAs PD</text>
          <text x="80" y="181">MEMS chip</text>
          <text x="194" y="181">Fixed mirror</text>
          <text x="290" y="86">IR input</text>
          <path stroke="#806b51" strokeWidth=".55" fill="none"
            d={`M231 63l14-15h12M191 86h-44l-7-7h-28M182 ${face}L201 121h52`} />
          <text x="261" y="50" textAnchor="start">Dichroic mirror</text>
          <text x="108" y="81" textAnchor="end">Beam splitter</text>
          <text x="257" y="123" textAnchor="start">Moving mirror</text>
        </g>
      )}
    </g>
  );
}
