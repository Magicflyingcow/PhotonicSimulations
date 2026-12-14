import React from "react";

// Decorative plates share a 360 × 180 coordinate system.
function repeat(count, draw) {
  return Array.from({ length: count }, (_, i) => draw(i));
}

function Interferometer() {
  // Hamamatsu FTIR engine, optical system (KACC0016E, p. 2).
  const reference = "#087e84";
  const measurement = "#c33721";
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
        <pattern id="ftir-contacts" width="5" height="5" patternUnits="userSpaceOnUse">
          <path d="M1 0v5" stroke="#dfb77e" strokeWidth="2.4" />
        </pattern>
      </defs>

      {/* Magnified MEMS die and its connection to the moving mirror. */}
      <path d="M108 125h19l12 12h30" strokeDasharray="3 3" />
      <g transform="translate(80 124) rotate(-29) skewX(10) scale(1 .78)">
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
      <path d="M150 132h14v7h-14zM187 132h12v7h-12zM228 132h12v7h-12zM165 136h21v4h-21z" fill="url(#ftir-metal)" />
      <path d="M150 164h90" strokeWidth="3" />
      <path d="M156 116v12m-3-9 3-3 3 3m-6 6 3 3 3-3" />

      {/* Separate the shared paths slightly so both beams remain visible. */}
      <g strokeWidth="2" strokeLinecap="round">
        <path d="M100 34v23h117v106M160 57V34M217 93h-44v42" stroke={reference} />
        <path d="M306 97H177v38M221 163V34" stroke={measurement} />
      </g>
      <g stroke="none">
        <path d="M96 41h8l-4 8zM156 47h8l-4-8zM127 53v8l8-4z" fill={reference} />
        <path d="M217 47h8l-4-8zM283 91v12l-12-6z" fill={measurement} />
      </g>
    </g>
  );
}

function Oscilloscope() {
  const wave = repeat(721, i => {
    const x = i / 2;
    const t = x - 142;
    const peak = t < 0 ? 0 : 142 * (1 - Math.exp(-t / 3)) * Math.exp(-t / 18);
    const noise = Math.sin(x * 1.8) * Math.sin(x * .85) * 5 + Math.cos(x * .52) * 1.8;
    const echo = 24 * Math.exp(-(((x - 242) / 4) ** 2));
    return `${x},${(119 - peak - echo + noise).toFixed(1)}`;
  }).join(" ");

  return (
    <g stroke="#225d54">
      <defs>
        <pattern id="graticule" width="24" height="24" patternUnits="userSpaceOnUse">
          <path d="M0 24V0H24" fill="none" opacity=".35" />
          <path d="M12 0v24M0 12h24" opacity=".13" strokeDasharray="1 3" />
        </pattern>
        <linearGradient id="pulse" x2="0" y2="1">
          <stop stopColor="#31776a" stopOpacity=".6" />
          <stop offset="1" stopColor="#31776a" stopOpacity=".04" />
        </linearGradient>
      </defs>
      <rect width="360" height="180" fill="url(#graticule)" />
      <path d="M0 120h360M144 0v180" opacity=".5" />
      <path d="M0 120h360M144 0v180" strokeDasharray=".8 4" strokeWidth="5" />
      <path d="M0 73h360" strokeDasharray="5 5" stroke="#b34d2c" />
      <polygon points={`0,120 ${wave} 360,120`} stroke="none" fill="url(#pulse)" />
      <polyline points={wave} strokeWidth="1.7" fill="none" strokeLinejoin="round" />
    </g>
  );
}

function Scanner() {
  return (
    <g transform="translate(180 90)" stroke="#354b67">
      <path d="M-167 0h334M0-90V90" strokeDasharray="4 5" opacity=".48" />
      <circle r="84" fill="none" strokeDasharray="1 4" />
      {repeat(60, i => (
        <g key={i} transform={`rotate(${6 * i})`}>
          <path d="M-3.5-76h7L2.7-57h-5.4Z" fill={i % 30 === 10 ? "#bd4b31" : "#f8f7ea"} />
          <path d="M-2-73h4L1.5-63h-3Z" fill="#69819c" opacity=".7" stroke="none" />
        </g>
      ))}
      <circle r="52" fill="#f4f4ec" fillOpacity=".45" />
      <g fill="none" strokeWidth="1.1" transform="rotate(-12)">
        {[-1, 1].map(sign => (
          <g key={sign} transform={`scale(${sign} 1)`}>
            <path d="M0-41C37-41 45 18 23 33Q14 42 0 42" />
            <path d="M2-27Q0-39 11-34Q20-34 20-25Q28-24 26-14Q35-8 30 3Q35 12 25 21Q23 32 14 33Q5 39 2 31Z" fill="#94a8bd" fillOpacity=".65" />
            <path d="M19-27q-9 0-8 9t-8 6M27-14q-13-1-10 8M30 4q-12 4-15-4T3 3M25 21q-2-14-11-9T4 9M14 33q-9-12 2-13" />
          </g>
        ))}
      </g>
      <path d="M-59 34 59-34M-62-27 62 27M-18-65 18 65" stroke="#ad4831" strokeWidth="1.4" />
      <circle r="4" fill="#ce492e" stroke="#fffdf8" />
    </g>
  );
}

function Diffraction() {
  return (
    <g transform="translate(180 90)" fill="none" stroke="#854835">
      {repeat(41, i => (
        <ellipse key={i} rx="126" ry="26" transform={`rotate(${(i - 20) * 1.65})`} opacity=".73" strokeWidth=".85" />
      ))}
      {repeat(8, i => <circle key={i} r={4 + i * 3} stroke="#a4462e" />)}
    </g>
  );
}

function Counts() {
  return (
    <g stroke="#554879">
      {repeat(78, i => {
        const x = 26 + i * 4;
        const height = (94 + 18 * Math.sin(i * 13)) * Math.exp(-(((x - 170) / 62) ** 2)) + 5 * (1 + Math.cos(i * 25.6));
        return <path key={i} d={`M${x} 144v-${height}`} strokeWidth="2.4" opacity=".75" />;
      })}
      <path d="M20 144h320M28 126h306" strokeDasharray="3 4" />
      <path d="M24 139C110 139 119 42 170 42s60 97 166 97" fill="none" strokeWidth="1.7" />
    </g>
  );
}

function Reflectance() {
  return (
    <g stroke="#376059" strokeWidth=".85">
      {repeat(32, i => {
        const points = repeat(80, j => {
          const x = j / 8;
          const y = i / 4;
          const height = 66 * Math.exp(-((x - 4) ** 2 + (y - 4) ** 2) / 3) + 36 * Math.exp(-((x - 7.5) ** 2 + (y - 3) ** 2) / 2);
          return `${(105 + x * 19 - y * 5).toFixed(1)},${(92 + y * 8 - x * 3 - height + 4 * Math.sin(x * 3 + y)).toFixed(1)}`;
        }).join(" ");
        return <polyline key={i} points={points} fill="#c4d8ce" />;
      })}
      <path d="M109 5 160 46 227 5" stroke="#ba4929" strokeWidth="1.7" fill="none" />
      <circle cx="160" cy="46" r="3.5" fill="#b44326" stroke="white" />
    </g>
  );
}

function Speckle() {
  return (
    <g transform="translate(180 90)">
      {repeat(620, i => {
        const r = Math.sqrt(i) * 3;
        return <circle key={i} cx={r * Math.sin(i * 134)} cy={r * Math.cos(i * 134)} r={1.75 + Math.cos(i)} fill="#8d542d" opacity={.6 + .35 * Math.sin(i)} />;
      })}
      <path d="M-152 0h304M0-85V85" stroke="#6c4228" strokeDasharray="3 3" />
      <circle r="78" stroke="#6c4228" fill="none" />
    </g>
  );
}

function Linearity() {
  return (
    <g transform="translate(70 24)" stroke="#355773" fill="none">
      <path d="M0 0v122h226M0 122 214 0" strokeDasharray="4 4" />
      <path d="M0 122Q99 61 130 53T222 42" strokeWidth="2" />
      {repeat(15, i => <circle key={i} cx={i * 15} cy={42 + 80 * Math.max(0, 1 - i / 12) ** 1.4} r="3" fill="#355773" />)}
    </g>
  );
}

function Equations() {
  return (
    <g fill="#6a4b38" fontSize="40" fontFamily="Georgia, serif" fontStyle="italic" textAnchor="middle">
      <text x="130" y="105">E =</text>
      <text x="213" y="78">hc</text>
      <path d="M171 90h84" stroke="#6a4b38" strokeWidth="1.5" />
      <text x="213" y="130">λ</text>
    </g>
  );
}

function Spectrometer() {
  return (
    <g>
      {repeat(300, i => {
        const intensity = .25 + .65 * Math.sin(i / 32) ** 2 + .1 * Math.cos(i);
        return <path key={i} d={`M${30 + i} 140v-${intensity * 105}`} stroke={`hsl(${270 - i * .9} 55% 48%)`} strokeWidth="1.1" />;
      })}
    </g>
  );
}

function Rangefinder() {
  return (
    <g transform="translate(180 157)" stroke="#355e52" fill="none">
      {repeat(6, i => <path key={i} d={`M-${i * 25} 0a1 1 0 0 1 ${i * 50} 0Z`} strokeDasharray="3 2" />)}
      {repeat(37, i => (
        <g key={i} transform={`rotate(${i * 5 - 90})`}>
          <path d="M0 0V-125" opacity=".2" />
          <circle cy={-80 + 18 * Math.sin(i / 2) + 6 * Math.cos(i)} r="2.8" fill="#355e52" />
        </g>
      ))}
      <path d="M0 0 68-105" stroke="#b44b32" strokeWidth="2" />
    </g>
  );
}

const plates = {
  "/ftir": ["#f1dfc8", Interferometer],
  "/pmt": ["#d2e3d9", Oscilloscope],
  "/medical-imaging": ["#d7e1ea", Scanner],
  "/lcos-slm": ["#f3d9cc", Diffraction],
  "/pmt-photon-counting": ["#e2ddec", Counts],
  "/reflectance-lab": ["#d3e3df", Reflectance],
  "/profile-sensor": ["#f2e6c8", Speckle],
  "/photon-counting-linearity": ["#d8e3e9", Linearity],
  "/common-equations": ["#eae0d1", Equations],
  "/microspectrometer": ["#eee6d8", Spectrometer],
  "/rangefinder": ["#d2e3d9", Rangefinder],
};

function Figure({ path }) {
  const [background, Drawing] = plates[path];
  return (
    <svg viewBox="0 0 360 180" style={{ background }} preserveAspectRatio="xMidYMid slice">
      <Drawing />
    </svg>
  );
}

export default React.memo(Figure);
