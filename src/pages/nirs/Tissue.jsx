import React, { memo, useId, useMemo } from "react";
import { channels } from "./model";

const inks = ["#f82579", "#366bff", "#00b99f"];
const anatomy = "M122 110Q164 100 220 100H390Q443 99 498 110V309Q461 320 390 320H220Q161 320 122 310Z";
const artery = "M112 255C183 240 198 262 254 232S331 177 398 192S456 235 517 221";
const vein = "M105 186C156 162 219 175 248 194S281 253 348 253S431 264 518 283";

const Layers = memo(function Layers({ id, separation }) {
  const outline = separation ? "M122 100H498V255H122Z" : anatomy;
  return (
    <g>
      <defs>
        <clipPath id={id + "tissue"}><path d={outline} /></clipPath>
        <linearGradient id={id + "skin"} x2="0" y2="1">
          <stop stopColor="#b35e45" /><stop offset=".035" stopColor="#edaf86" />
          <stop offset=".15" stopColor="#fcd0a0" /><stop offset=".83" stopColor="#f6b38b" />
          <stop offset=".96" stopColor="#df916f" /><stop offset="1" stopColor="#af5940" />
        </linearGradient>
        <radialGradient id={id + "lipid"} cx=".3" cy=".3" r=".8">
          <stop stopColor="#fff4c2" /><stop offset=".75" stopColor="#ffdb88" />
          <stop offset="1" stopColor="#e7a946" />
        </radialGradient>
        <pattern id={id + "fat"} width="46" height="29" patternUnits="userSpaceOnUse">
          <rect width="46" height="29" fill="#efbb6f" />
          {[[5, 7, 10], [24, 5, 9], [42, 6, 8], [14, 23, 10], [33, 21, 9]].map(([x, y, r]) =>
            <ellipse key={x} cx={x} cy={y} rx={r} ry={r * .89} fill={`url(#${id}lipid)`} stroke="#fbd993" />)}
        </pattern>
        <linearGradient id={id + "fibre"} x2="0" y2="1">
          <stop stopColor="#af4e42"/><stop offset=".22" stopColor="#e98677"/>
          <stop offset=".62" stopColor="#cd6054"/><stop offset="1" stopColor="#9d4237"/>
        </linearGradient>
        <linearGradient id={id + "shell"} x2=".22" y2="1">
          <stop stopColor="#abbcc9"/><stop offset=".22" stopColor="#f9fbfe"/>
          <stop offset=".48" stopColor="#c1cfdb"/><stop offset="1" stopColor="#637989"/>
        </linearGradient>
      </defs>
      <path d={outline} fill={`url(#${id}skin)`} stroke="#b8785d" strokeWidth="1.5" />
      <g clipPath={`url(#${id}tissue)`}>
        <path d="M110 135Q152 121 192 127T281 124T374 126T433 125T520 136V287Q441 300 411 293T315 296T216 294T109 288Z"
          fill={`url(#${id}fat)`} stroke="#d88058" strokeWidth="2" />
        <path d="M110 173Q172 151 244 162T390 158T518 171V261Q458 276 351 275T210 268T111 263Z" fill="#c46458" />
        {Array.from({ length: 9 }, (_, i) => (
          <g key={i} transform={`translate(0 ${i * 12})`}>
            <path d={`M105 174 Q180 ${139 + i * 4} 282 161T520 ${168 - i * 2}l0 12Q400 ${176 - i} 280 175T105 187Z`}
              fill={`url(#${id}fibre)`} stroke="#f3ac91" strokeWidth="1" />
            <path d={`M105 180Q180 ${145 + i * 4} 282 167T520 ${174 - i * 2}`}
              stroke="#ffc1a5" strokeWidth="1.2" strokeDasharray="2 4" fill="none" opacity=".6" />
          </g>
        ))}
        <g stroke="#973939" strokeWidth="1.8" fill="none">
          {Array.from({ length: 14 }, (_, i) => (
            <path key={i} transform={`translate(${125 + i * 29} ${i % 2 ? 5 : 0})`}
              d="M3 132C4 109 12 109 13 129S18 140 28 128M14 127q-3 12 6 20" opacity=".6" />
          ))}
          <path d="M187 254Q177 228 205 219T239 177T221 136M391 192Q427 189 434 155T480 131M264 222Q290 202 269 169L278 127M356 197Q388 210 401 248T440 283" strokeWidth="3.4"/>
          <path d="M280 216C214 250 183 146 147 177S222 211 230 168S168 144 160 121M396 191Q464 206 479 175T521 153M359 209C359 247 387 221 399 266M453 220Q440 238 463 251" />
        </g>
        <g fill="none" stroke="#344d86">
          <path d="M170 177Q191 165 217 138M281 224Q276 246 242 257T203 297M329 249Q343 198 389 217T464 189M402 259Q395 290 363 295" strokeWidth="3.5" />
          <path d="M156 173Q121 140 158 135M204 181Q179 186 184 216M213 280Q176 250 162 297M341 246Q378 225 367 182T344 138M415 269Q433 237 493 251" strokeWidth="2" />
          <path d={vein} stroke="#49375b" strokeWidth="15" />
          <path d={vein} stroke="#5862a0" strokeWidth="12" />
          <path d={vein} stroke="#adb8eb" strokeWidth="2" transform="translate(0 -3)" opacity=".75" />
        </g>
      </g>
    </g>
  );
});

const Probe = memo(function Probe({ id, focus, separation }) {
  return (
    <g>
      <g transform={separation ? `translate(${310 - separation * 5} 112) scale(.4 .7) translate(-310 -100)` : undefined}>
        <path d="M205 51V39H415V51" fill="#344958" stroke="#1a354a" />
        <path d="M220 42H400" stroke="#c6d1d9" strokeWidth="3" strokeDasharray="5 7" />
        <rect x="216" y="49" width="188" height="49" rx="6" fill={`url(#${id}shell)`} stroke="#2e4657" />
        <rect x="226" y="57" width="168" height="35" rx="4" fill="#203544" />
        {inks.map((ink, i) => (
          <g key={ink} transform={`translate(${258 + i * 52} 74)`} opacity={focus === -1 || focus === i ? 1 : .28}>
            <rect x="-20" y="-12" width="40" height="24" rx="2" fill="#ffe1a4" />
            <rect x="-15" y="-10" width="30" height="20" rx="1" fill={ink} />
            <path d="M-12-7H12M-12-3H12M-12 1H12M-12 5H12" stroke="white" opacity=".45" />
            <path d="M-18 0Q-10-16 0 0" fill="none" stroke="#fff" strokeWidth="1.5" />
            <ellipse cy="18" rx="17" ry="7" fill={ink} stroke="#d6ebee" />
          </g>
        ))}
      </g>
      <g transform={separation ? `translate(${310 + separation * 5} 112) scale(.4 -.7) translate(-310 -320)` : undefined}>
        <path d="M205 365v13H415v-13" fill="#344958" stroke="#1a354a" />
        <path d="M220 373H400" stroke="#c6d1d9" strokeWidth="3" strokeDasharray="5 7" />
        <rect x="221" y="322" width="178" height="44" rx="5" fill={`url(#${id}shell)`} stroke="#40566a" />
        <rect x="237" y="327" width="146" height="30" rx="2" fill="#1b2c41"/>
        <rect x="246" y="331" width="128" height="20" fill="#345879" stroke="#82b0cd" />
        <path d="M254 332v18m10 0v-18m10 0v18m10 0v-18m10 0v18m10 0v-18m10 0v18m10 0v-18m10 0v18m10 0v-18m10 0v18m10 0v-18" stroke="#93bdd0" />
        <path d="M237 352H383" stroke="#ecc46a" strokeWidth="3" />
      </g>
    </g>
  );
});

function Beams({ focus, current, time }) {
  return inks.map((ink, i) => {
    const x = 258 + i * 52;
    const path = `M${x} 94L${x + 14} 148l-25 30 17 39 -12 41 19 25L${274 + i * 36} 331`;
    const strength = current[i] / [3.45, 4.45, 4.65][i];
    return (
      <g key={ink} opacity={focus === -1 || focus === i ? 1 : .09} fill="none" stroke={ink}>
        <path d={path} strokeWidth="52" opacity=".13" strokeLinejoin="round"/>
        <path d={path} strokeWidth="22" opacity=".22" strokeLinejoin="round"/>
        <path d={path} strokeWidth="5" strokeLinejoin="round" opacity=".94" />
        <path d={path} stroke="#fff" strokeWidth="3" strokeLinecap="round" strokeDasharray="3 24"
          strokeDashoffset={-time * 88} opacity={Math.min(1, strength)} />
        <ellipse cx={274 + i * 36} cy="331" rx="15" ry={7 * strength} fill={ink} stroke="white" fillOpacity=".85" />
      </g>
    );
  });
}

// The arcs show a spread of possible scattered returns, not ray-traced
// trajectories. Package positions use the same 10 SVG units/mm as the ruler.
function scatteredPath(distance, channel, spread) {
  const from = 310 - distance / 2 + (channel - 1) * 20;
  const to = 310 + distance / 2 + (channel - 1) * 12;
  const depth = distance * (.38 - .066 * channel + .07 * spread);
  const points = [];
  for (let n = 0; n <= 36; n++) {
    const angle = n * Math.PI / 36;
    const envelope = Math.sin(angle);
    const wiggle = Math.min(6, distance * .035) * envelope;
    const seed = 5 * n + 18 * channel + spread * 3;
    const x = from + (to - from) * (1 - Math.cos(angle)) / 2 + wiggle * Math.sin(seed * 7);
    const y = 109 + depth * envelope + wiggle * Math.cos(seed * 1.7);
    points.push(`${x.toFixed(1)},${y.toFixed(1)}`);
  }
  return "M" + points.join("L");
}

function Reflectance({ separation, focus, current, time }) {
  const distance = separation * 10;
  const from = 310 - distance / 2, to = 310 + distance / 2;
  const paths = useMemo(() => inks.map((_, i) =>
    [-2, -1, 0, 1, 2].map(j => scatteredPath(distance, i, j))), [distance]);
  return (
    <g fill="#31485c" fontSize="15">
      <g stroke="#52677a" strokeWidth="1.3" fill="none">
        <path d={`M${from} 59V20M${to} 59V20M${from} 29H${to}`} />
        <path d={`M${from + 7} 25l-7 4 7 4M${to - 7} 25l7 4-7 4`} />
      </g>
      <rect x="275" y="14" width="70" height="28" fill="var(--plot)" />
      <text textAnchor="middle" x="310" y="34" fontWeight="600">{separation} mm</text>
      <text textAnchor="end" x={from - 9} y="60">LEDs</text>
      <text x={to + 9} y="60">Photodiode</text>
      {paths.map((bundle, i) => {
        const colour = inks[i];
        const bright = Math.max(.28, Math.min(1, (Math.log10(Math.max(1e-12, current[i])) + 7) / 6));
        return (
          <g key={colour} opacity={focus === -1 || focus === i ? 1 : .06} stroke={colour} fill="none" strokeLinejoin="round">
            {bundle.map((d, j) => <path key={j} d={d} strokeWidth={j === 2 ? 30 : 6} opacity=".14" />)}
            <path d={bundle[2]} strokeWidth="5" />
            <path d={bundle[2]} stroke="white" strokeWidth="3" strokeLinecap="round" strokeDasharray="3 21"
              strokeDashoffset={-time * 88} />
            <ellipse cx={to + (i - 1) * 12} cy="109" rx="6" ry="4" fill={colour} stroke="white" opacity={bright} />
          </g>
        );
      })}
      <g fontSize="14" textAnchor="end">
        {[0, 5, 10, 15, 20].map(d => (
          <g key={d} transform={`translate(0 ${112 + 10 * d})`}>
            <text x="55" y="5">{d}</text>
            <path d="M61 0H70" stroke="#52677a" />
          </g>
        ))}
        <text x="60" y="343">mm</text>
      </g>
      <text x="559" y="134">Skin</text>
      <text x="559" y="182">Fat</text>
      <text x="559" y="274">Muscle</text>
      {channels.map(({ nm, colour }, i) => (
        <g key={nm} fill={colour} transform={`translate(${158 + 114 * i} 394)`} opacity={focus === -1 || focus === i ? 1 : .4}>
          <circle r="5" /><text x="13" y="5">{nm} nm</text>
        </g>
      ))}
    </g>
  );
}

export function Tissue({ time, sample, focus = -1, compact = false, separation }) {
  const id = useId();
  const { saturation, pulse, current } = sample;
  const colour = `hsl(${342 + saturation * .26} 76% ${26 + saturation * .24}%)`;
  return (
    <g>
      <g transform={separation ? "translate(70 112) scale(1.277 1.57) translate(-122 -100)" : undefined}>
        <Layers id={id} separation={!!separation} />
        <g clipPath={`url(#${id}tissue)`} fill="none">
          <path d={artery} stroke="#762132" strokeWidth={17 + pulse * 4} />
          <path d={artery} stroke={colour} strokeWidth={14 + pulse * 4} />
          <path d={artery} stroke="#ffb098" strokeWidth="2" transform="translate(0 -4)" opacity=".73"/>
          <path d={artery} stroke="#ff847d" strokeWidth="4.5" strokeLinecap="round" strokeDasharray="5 16" strokeDashoffset={-time * 34}/>
          <path d={vein} stroke="#b9c6ec" strokeWidth="3" strokeLinecap="round" strokeDasharray="6 18" strokeDashoffset={time * 22}/>
        </g>
      </g>
      <Probe id={id} focus={focus} separation={separation} />
      {separation
        ? <Reflectance separation={separation} time={time} current={current} focus={focus} />
        : <Beams time={time} current={current} focus={focus} />}
      {!compact && !separation && (
        <g fill="#31485c" fontSize="15">
          <g textAnchor="middle" fontWeight="600">
            <text x="310" y="24">Co-packaged LEDs</text>
            <text x="310" y="403">Silicon photodiode</text>
          </g>
          {channels.map(({ nm, colour }, i) => (
            <g key={nm} fill={colour} opacity={focus === -1 || focus === i ? 1 : .5}>
              <circle cx="439" cy={44 + i * 21} r="4.6"/>
              <text x="452" y={49 + i * 21}>{nm} nm</text>
            </g>
          ))}
          <path d="M94 117H145M94 148H153M94 212H158M464 221L507 195h9M453 269L506 258h10" fill="none" stroke="white" strokeWidth="3"/>
          <path d="M94 117H145M94 148H153M94 212H158M464 221L507 195h9M453 269L506 258h10" fill="none" stroke="#415769" strokeWidth="1.2"/>
          <text x="82" y="122" textAnchor="end">Skin</text>
          <text x="82" y="153" textAnchor="end">Fat</text>
          <text x="82" y="217" textAnchor="end">Muscle</text>
          <text x="525" y="199">Artery</text>
          <text x="525" y="263">Vein</text>
        </g>
      )}
    </g>
  );
}
