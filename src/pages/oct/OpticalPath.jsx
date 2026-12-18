import React, { useId } from "react";

function Lens({ id, x, y, radius, vertical = false }) {
  return (
    <g transform={`translate(${x} ${y}) rotate(${vertical ? 90 : 0})`}>
      <path d={`M0 -${radius} Q15 0 0 ${radius} Q-15 0 0 -${radius}Z`}
        fill={`url(#${id}-glass)`} stroke="#34768a" strokeWidth="1.4" />
      <path d={`M-1 -${radius * .75} Q-8 0 -1 ${radius * .75}`} stroke="white" fill="none" />
    </g>
  );
}

function Light({ d, colour }) {
  return (
    <g fill="none" stroke={colour} strokeLinecap="round">
      <path d={d} strokeWidth="7" opacity=".12" />
      <path d={d} strokeWidth="2.5" />
      <path d={d} strokeWidth="1.7" stroke="white" className="oct-light" />
    </g>
  );
}

export function Eye({ offset = 0 }) {
  const id = useId();
  // Cornea faces left. The illuminated arc on the back wall is the retina.
  return (
    <g transform="translate(504 153)">
      <defs>
        <radialGradient id={`${id}-eye`} cx=".36" cy=".38" r=".66">
          <stop stopColor="#f9fdff" /><stop offset=".68" stopColor="#daeaf2" />
          <stop offset="1" stopColor="#91b6c8" />
        </radialGradient>
        <linearGradient id={`${id}-lens`} x2=".9" y2=".35">
          <stop stopColor="#6daabb" /><stop offset=".48" stopColor="#faffff" /><stop offset="1" stopColor="#95cbdb" />
        </linearGradient>
      </defs>
      <path d="M62 19Q71 35 94 42l-4 16Q72 54 47 47" fill="#ebbb99" stroke="#965748"/>
      <path d="M63 30l27 18m-33-13 32 17" stroke="#be7859" />
      <circle r="77" fill="#fbf6ed" stroke="#65727a" strokeWidth="1.6" />
      <circle r="72" fill="#8a3e33" />
      <circle r="68" fill="#f6a166" />
      <circle r="64" fill={`url(#${id}-eye)`} />
      <path d="M-66-40Q-104 0-66 40L-51 32V-32Z" fill={`url(#${id}-lens)`} stroke="#597f92" strokeWidth="1.5" />
      <path d="M-67-34Q-94 0-67 34" stroke="white" strokeWidth="2" fill="none"/>
      {[-1, 1].map(s => (
        <g key={s} transform={`scale(1 ${s})`}>
          <path d="M-67 35Q-63 18-66 10L-60 13L-54 31L-36 49Q-60 45-67 35" fill="#245368" />
          <path d="M-62 36Q-60 33-61 20M-55 38L-59 24M-50 41L-55 33" stroke="#62abb2" />
          <path d="M-58 32L-49 20L-45 39M-39 46L-48 21" fill="none" stroke="#855744" />
          <path d="M54 33Q65 12 59-13M59 24Q60 10 50 4M46 38Q27 51 12 50" stroke="#b35b46" opacity=".54" fill="none" />
        </g>
      ))}
      <ellipse cx="-48" rx="14" ry="28" fill={`url(#${id}-lens)`} stroke="#487e90" strokeWidth="1.4" />
      <path d="M-51-22Q-66 0-51 22" fill="none" stroke="white" strokeWidth="2" />
      <path d="M60.8-20A64 64 0 0 1 60.8 20" stroke="#b52920" strokeWidth="2.5" fill="none" />
      <circle cx={Math.sqrt(64 ** 2 - offset ** 2)} cy={offset} r="10" fill="#f44321" opacity=".21" />
    </g>
  );
}

const spectrum = ["#6146be", "#485fc8", "#168bc4", "#0aa0a2", "#389e75", "#bdac25", "#f6a319", "#ed6223", "#d22536"];

function Spectrometer({ id, raw, pixel }) {
  const groups = Math.ceil(raw.length / 16);
  return (
    <g>
      <rect x="13" y="247" width="574" height="164" rx="7" fill="#e4ebf0" stroke="#bac9d3" />
      <path d="M22 272h556" stroke="#c0ced7" />
      <text x="49" y="265" className="oct-caption">Spectrometer</text>
      <text x="570" y="265" textAnchor="end">{raw.length.toLocaleString("en-GB")} pixels</text>
      <rect x="54" y="321" width="28" height="18" rx="2" fill={`url(#${id}-metal)`} stroke="#475764" />
      <path d="M82 330L128 311H220V349H128Z" fill="#bf3f74" opacity=".15" />
      {[-1, 0, 1].map(i => <path key={i} d={`M82 330L128 ${330 + i * 18}h88`} stroke="#ac3869" fill="none" />)}
      <Lens id={id} x={128} y={330} radius={29} />
      {spectrum.map((colour, i) => {
        const y = 330 + (i - 4) * 6;
        const target = 330 + (i - 4) * 11;
        return (
          <g key={colour} fill={colour} stroke={colour}>
            <path d={`M216 312L365 ${y - 18}L520 ${target}L365 ${y + 18}L216 348Z`}
              fillOpacity=".10" strokeOpacity=".34" strokeWidth=".7" />
            <path d={`M216 330L365 ${y}L520 ${target}`} fill="none" strokeWidth="1.4" />
          </g>
        );
      })}
      <g transform="translate(216 330) rotate(-14)">
        <rect x="-6" y="-32" width="12" height="64" fill="#c6d9e4" stroke="#35475c"/>
        <path d="M0-31V31" stroke="#405775" strokeWidth="10" strokeDasharray="1 2" />
      </g>
      <Lens id={id} x={365} y={330} radius={49} />
      <rect x="517" y="278" width="29" height="104" rx="2" fill={`url(#${id}-metal)`} stroke="#41505d" />
      <path d="M548 281v98" stroke="#ab7925" strokeDasharray="2 2" strokeWidth="6"/>
      <rect x="520" y="281" width="20" height="98" fill="#132330" />
      {Array.from({ length: groups }, (_, i) => (
        <rect key={i} x="521" y={282 + 96 * i / groups} width="18" height={80 / groups}
          fill={spectrum[Math.round(i * 8 / (groups - 1))]}
          opacity={.22 + .78 * Math.min(1, raw[Math.floor((i + .5) * raw.length / groups)])} />
      ))}
      {pixel != null && <path d={`M553 ${282 + 96 * (pixel + .5) / raw.length}l13 -6v12Z`} fill="#c00" />}
      <g textAnchor="middle">
        <text x="125" y="396">Collimator</text>
        <text x="233" y="396">Grating</text>
        <text x="362" y="396">Focus lens</text>
        <text x="501" y="396">Linear image sensor</text>
      </g>
    </g>
  );
}

function Laser({ id, wavelength, position }) {
  return (
    <g>
      <text x="66" y="24" textAnchor="middle" className="oct-caption">Swept laser</text>
      <rect x="13" y="35" width="102" height="50" rx="5" fill={`url(#${id}-metal)`} stroke="#3c5064" />
      <rect x="20" y="41" width="88" height="38" rx="2" fill="#112636" />
      <text x="64" y="57" textAnchor="middle" fill="white" fontSize="13">{wavelength.toFixed(1)} nm</text>
      <path d="M26 70h76" stroke="#607c90" strokeWidth="2" />
      <path d={`M${26 + 76 * position} 63v12`} stroke="#ff705a" strokeWidth="3" />
      <Light d="M115 60H147Q170 60 170 86V107" colour="#c72c20" />
      <Light d="M170 107V83Q170 60 147 60Q133 60 133 82V141Q133 167 105 167H60Q31 167 31 193V286Q31 303 50 303H119" colour="#007e84" />
      <Light d="M170 107C135 107 170 194 114 194H96Q68 194 68 222V342Q68 365 91 365H119" colour="#b02a56" />
      <circle cx="144" cy="60" r="16" stroke="#3c5064" strokeWidth="1.6" fill="#fff" />
      <path d="M138 66a9 9 0 1 1 12 0m-1-7 1 7 7-2" fill="none" stroke="#304f64" strokeWidth="2" />
      <text x="167" y="24" textAnchor="middle">Circulator</text>
      <path d="M156 30l-7 12" stroke="#647d91" />
      <text x="165" y="221" textAnchor="middle">Complementary outputs</text>
      <path d="M27 211l4 7 4-7M64 224l4 7 4-7" fill="none" stroke="#405264" strokeWidth="2" />
    </g>
  );
}

function Receiver({ id, line, cursor }) {
  const difference = line.raw[cursor];
  return (
    <g>
      <rect x="13" y="247" width="574" height="164" rx="7" fill="#e4ebf0" stroke="#bac9d3" />
      <path d="M86 274H570" stroke="#becfda" />
      <text x="96" y="266" className="oct-caption">Balanced detector</text>
      <text x="568" y="266" textAnchor="end">k-clock · {line.raw.length.toLocaleString("en-GB")} samples</text>
      {[line.a[cursor], line.b[cursor]].map((value, i) => (
        <g key={i} transform={`translate(120 ${303 + i * 62})`}>
          <rect x="-5" y="-9" width="18" height="18" rx="2" fill={`url(#${id}-metal)`} stroke="#405264" />
          <rect x="10" y="-17" width="108" height="34" rx="3" fill="white" stroke="#566c81" />
          <path d="M20 -9V9M20 0h24m-2-10V10M25-9v18l16-9Z" stroke="#41576a" fill="#41576a" />
          <text x="80" y="-1" textAnchor="middle" fontSize="13">Diode {i ? "B" : "A"}</text>
          <rect x="53" y="5" width="55" height="5" fill="#dfe6ec" />
          <rect x="53" y="5" width={55 * Math.min(1, value / .8)} height="5" fill={i ? "#b02a56" : "#007e84"} />
        </g>
      ))}
      <path d="M238 303H260V315H288M238 365H260V353H288M362 334H420" stroke="#374c63" strokeWidth="2" fill="none" />
      <path d="M288 289V379L365 334Z" fill="white" stroke="#374c63" strokeWidth="2" />
      <path d="M295 315h14m-7-7v14m-7 31h14" stroke="#374c63" strokeWidth="2" />
      <path d="M405 329l9 5-9 5" stroke="#374c63" strokeWidth="2" fill="none" />
      <text x="315" y="397" textAnchor="middle">A − B</text>
      <rect x="420" y="296" width="138" height="76" rx="4" fill="#122739" stroke="#506681" />
      <path d="M432 334h114m-57-25v50" stroke="#59768c" strokeDasharray="3 3" />
      <path d={`M489 334h${Math.max(-56, Math.min(56, difference * 185))}`} stroke="#5edef0" strokeWidth="7" />
      <text x="489" y="321" textAnchor="middle" fontSize="17" fill="white">{difference > 0 ? "+" : ""}{difference.toFixed(3)}</text>
      <text x="489" y="358" textAnchor="middle" fontSize="12" fill="#e1ebf4">Difference (a.u.)</text>
      <text x="489" y="397" textAnchor="middle">Digitiser</text>
    </g>
  );
}

export default function OpticalPath({ fraction, line, running, pixel, laser, cursor }) {
  const id = useId();
  const offset = 38 * (fraction - .5);
  const spot = 504 + Math.sqrt(64 ** 2 - offset ** 2);
  const dy = -offset * 51 / (spot - 439);
  const angle = Math.atan2(dy, 87) * 90 / Math.PI;
  const sample = "#c72c20", reference = "#00817f";
  return (
    <svg className="oct-optics" viewBox="0 0 600 424" data-running={running} role="img"
      aria-label={laser
        ? "A swept laser sends light through a circulator and a 50:50 coupler to the reference mirror and eye. The two complementary outputs go to a balanced detector. A digitiser samples the difference between the photodiode currents."
        : "An 850 nm SLD feeds a fibre coupler. One arm reflects from a fixed mirror. A scanning mirror steers the other across the retina. The combined return enters a spectrometer with a collimator, diffraction grating, focusing lens and linear image sensor."}>
      <defs>
        <linearGradient id={`${id}-metal`} x2="0" y2="1">
          <stop stopColor="#607486"/><stop offset=".32" stopColor="#fff"/><stop offset=".56" stopColor="#b7c8d1"/><stop offset="1" stopColor="#526573"/>
        </linearGradient>
        <linearGradient id={`${id}-glass`}>
          <stop stopColor="#5b9baa"/><stop offset=".5" stopColor="#d7f7fc"/><stop offset="1" stopColor="#8cbac7"/>
        </linearGradient>
      </defs>
      {laser ? <Receiver id={id} line={line} cursor={cursor} /> : <Spectrometer id={id} raw={line.raw} pixel={pixel} />}
      <Eye offset={offset} />
      {laser ? (
        <Laser id={id} wavelength={laser.wavelengths[cursor]} position={cursor / (line.raw.length - 1)} />
      ) : (
        <>
          <g stroke="#3c5064" fill={`url(#${id}-metal)`}>
            <path d="M15 50h26M15 60h26M15 70h26" strokeWidth="3" />
            <rect x="32" y="43" width="52" height="34" rx="4" />
            <rect x="39" y="39" width="8" height="42" rx="1" />
            <rect x="84" y="52" width="17" height="16" rx="2" />
            <rect x="53" y="54" width="23" height="12" fill="#203448" />
            <path d="M57 60h15" stroke="#ff5550" strokeWidth="4" />
          </g>
          <Light d="M101 60C151 60 109 107 170 107" colour={sample} />
          <text x="64" y="25" textAnchor="middle" className="oct-caption">850 nm SLD</text>
          <Light d="M170 107C104 107 115 172 59 172Q31 172 31 201V311Q31 330 54 330" colour="#a43d76" />
          <path d="M114 66l10 2-3-9M34 212l-3 7-3-7" fill="none" stroke="#405264" strokeWidth="2"/>
          <text x="135" y="199" textAnchor="middle">Combined return</text>
          <path d="M73 205H45l-14 12" fill="none" stroke="#788794" />
        </>
      )}
      <Light d="M170 107C243 107 199 46 264 46H360" colour={reference} />
      <path d="M262 46L302 35H360V57H302Z" fill={reference} opacity=".15"/>
      <path d="M262 46L302 35H360M262 46L302 57H360" fill="none" stroke={reference} />
      <Lens id={id} x={302} y={46} radius={18} />
      <rect x="360" y="25" width="10" height="42" fill={`url(#${id}-metal)`} stroke="#335465" />
      <path d="M360 25v42" stroke={reference} strokeWidth="3" />
      <path className="oct-light" d="M360 46H264C199 46 243 107 170 107" fill="none" stroke="white" strokeWidth="1.6" />
      <Light d="M170 107H285Q301 107 301 120V153" colour={sample} />
      <path d="M301 118L293 131V145L309 161V131Z" fill={sample} opacity=".16" />
      <Lens id={id} x={301} y={131} radius={13} vertical />
      <rect x="143" y="96" width="57" height="22" rx="10" fill={`url(#${id}-metal)`} stroke="#344856" />
      <path d="M149 102C168 102 175 112 194 112M149 112C168 112 175 102 194 102" fill="none" stroke="#354761" strokeWidth="1.8"/>
      <g transform={`translate(301 153) rotate(${angle})`}>
        <circle r="9" fill="#7892a4" stroke="#324356" />
        <path d="M-17-17L17 17" stroke="#203649" strokeWidth="7" />
        <path d="M-15-19L19 15" stroke="#91c2d0" strokeWidth="3" />
      </g>
      <Lens id={id} x={388} y={153} radius={25} />
      <path d={`M301 153L388 ${153 + dy - 4}L439 147L${spot} ${153 + offset}L439 159L388 ${153 + dy + 4}Z`}
        fill={sample} opacity=".18" />
      <Light d={`M301 153L388 ${153 + dy}L439 153L${spot} ${153 + offset}`} colour={sample} />
      <path className="oct-light" stroke="#fff" strokeWidth="1.5" fill="none"
        d={`M${spot} ${153 + offset}L439 153L388 ${153 + dy}L301 153V120Q301 107 285 107H170`} />
      <circle cx={spot} cy={153 + offset} r="4" fill="white" stroke={sample} strokeWidth="2"/>
      <path d="M319 49l7-3-7-3M344 53l-7 3 7 3M266 104l7 3-7 3"
        fill="none" stroke="#405264" strokeWidth="2"/>
      <g textAnchor="middle">
        <text x={laser ? 218 : 185} y="139">50:50 coupler</text>
        <text x="333" y="17">Fixed mirror</text>
        <text x="299" y="197">Scan mirror</text>
        <text x="383" y="115">Scan lens</text>
        <text x="504" y="45">Retina</text>
        <path d="M530 48L576 74V128L566 139M299 181v-15" stroke="#788794" fill="none" />
      </g>
    </svg>
  );
}
