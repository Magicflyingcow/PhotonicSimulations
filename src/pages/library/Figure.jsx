import React from "react";

// Decorative plates share a 360 × 180 coordinate system.
function repeat(count, draw) {
  return Array.from({ length: count }, (_, i) => draw(i));
}

function Interferometer() {
  return (
    <g stroke="#583b2c" fill="none" strokeLinejoin="round" transform="translate(18 10) scale(.9)">
      <defs>
        <linearGradient id="metal" x2="0" y2="1">
          <stop stopColor="#76533b" />
          <stop offset=".28" stopColor="#f8ebcd" />
          <stop offset=".5" stopColor="#bc9472" />
          <stop offset="1" stopColor="#624331" />
        </linearGradient>
        <g id="mirror">
          <ellipse rx="33" ry="7" cy="29" fill="#795539" opacity=".14" stroke="none" />
          <path d="M-24 17v9l47 17v-9z" fill="#805f47" />
          <path d="m23 43 8-4v-9l-8 4z" fill="#543828" />
          <path d="m-24 17 8-4 47 17-8 4z" fill="#fff2d6" />
          <path d="M-19-38 19-24v54l-38-14z" fill="#fffae8" />
          <path d="M-16-33 16-21v46L-16 13z" fill="#cfa888" />
          <path d="M-16 4 9-24M-16 10 14-23M-13 14 16-18" stroke="#ffeccd" strokeWidth="2" />
          <path d="M-19-38l7-3 38 14v54l-7 3v-54z" fill="#805f47" />
          <path d="m-19-38 7-3 38 14-7 3z" fill="#faead1" />
        </g>
      </defs>
      <path d="M25 150 340 27M58 40l283 111" strokeDasharray="4 5" opacity=".45" />
      <use href="#mirror" transform="translate(268 54)" />
      <use href="#mirror" transform="translate(92 54) scale(-1 1)" />
      <ellipse cx="81" cy="146" rx="44" ry="7" fill="#795539" opacity=".15" stroke="none" />
      <g transform="translate(89 124) rotate(-21)">
        <rect x="-30" y="-17" width="48" height="34" fill="url(#metal)" />
        <ellipse cx="-30" rx="8" ry="17" fill="#936a50" />
        {repeat(6, i => <path key={i} d={`M${i * 3 - 22} -17q-16 17 0 34`} opacity=".8" />)}
        <ellipse cx="18" rx="8" ry="17" fill="#f4deba" />
        <ellipse cx="18" rx="5" ry="12" fill="#64432f" />
        <ellipse cx="18" rx="3" ry="6" fill="#f76c35" />
      </g>
      <g transform="translate(268 124) rotate(21)">
        <rect x="-16" y="-18" width="36" height="36" rx="4" fill="url(#metal)" />
        <ellipse cx="-16" rx="10" ry="18" fill="#493327" />
        <ellipse cx="-16" rx="7" ry="14" fill="#efa76d" />
        {repeat(4, i => <path key={i} d={`M${i * 4 + 4} -18q18 18 0 36`} />)}
      </g>
      <path d="m149 71 62-22v58l-62 22z" fill="#fffbed" fillOpacity=".7" transform="skewY(20) translate(0 -65)" />
      <path d="M106 117 268 54M92 54l161 64" stroke="#ed5628" strokeWidth="7" opacity=".25" />
      <path d="M106 117 268 54M92 54l161 64" stroke="#dd4325" strokeWidth="2.5" />
      <path d="M106 117 268 54M92 54l161 64" stroke="#fff8ae" strokeWidth=".9" />
      <path d="M151 61v56h60V61zm3 3h54v50h-54z" fill="#fbf2d6" />
      <path d="M151 61h60l4-2h-60zm60 0 4-2v56l-4 2z" fill="#946e53" />
      <path d="m155 100 34-36m-29 42 40-42m-29 50 36-40" stroke="white" opacity=".6" />
      <circle cx="180" cy="89" r="3" stroke="none" fill="#fff8d4" />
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
