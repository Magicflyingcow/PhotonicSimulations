import React, { useId, useState } from "react";

const ticks = [0, 0.25, 0.5, 0.75, 1];
const format = value => Number(value.toPrecision(3)).toString();

// Map physical coordinates rather than sample indices. FFT bins are uniformly
// spaced in wavenumber, so their wavelength spacing varies across the chart.
export default function Trace({ x, domain, axis, unit, series, cursor, reverse, ceiling, gradient, xTicks = ticks }) {
  const id = useId();
  const [inspect, setInspect] = useState(null);
  const [min, max] = domain;
  const span = max - min;
  const px = i => 1000 * (x[i] - min) / span;
  const py = value => 200 - 200 * value / ceiling;
  const live = cursor !== undefined;
  const focus = inspect === null ? null : Math.min(inspect, x.length - 1);

  function hover(event) {
    const rect = event.currentTarget.getBoundingClientRect();
    const target = min + span * (event.clientX - rect.left) / rect.width;
    let i = 0;
    while (i < x.length - 1 && (x[i] + x[i + 1]) / 2 < target) i++;
    setInspect(i);
  }

  return (
    <div className="ftir-chart">
      <div className="ftir-plot" onPointerDown={hover} onPointerMove={hover} onPointerLeave={() => setInspect(null)}
        role="slider" tabIndex={0} aria-label={`Inspect ${axis}`} aria-valuemin={0} aria-valuemax={x.length - 1}
        aria-valuenow={focus ?? 0} aria-valuetext={`${x[focus ?? 0].toFixed(2)} ${unit}, ${series.map(s => s.name + " " + format(s.data[focus ?? 0])).join(", ")}`}
        onFocus={() => setInspect(i => i ?? 0)} onBlur={() => setInspect(null)}
        onKeyDown={event => {
          const positions = { ArrowRight: (focus ?? 0) + 1, ArrowLeft: (focus ?? 0) - 1, Home: 0, End: x.length - 1 };
          if (event.key === "Escape") setInspect(null);
          if (Object.hasOwn(positions, event.key)) {
            event.preventDefault();
            setInspect(Math.max(0, Math.min(x.length - 1, positions[event.key])));
          }
        }}>
        {ticks.map(t => (
          <span key={t} className="ftir-y-tick" style={{ bottom: `${t * 100}%` }}>{format(t * ceiling)}</span>
        ))}
        {xTicks.map(t => (
          <span key={t} className="ftir-x-tick" style={{ left: `${t * 100}%` }}>{Number((min + t * span).toFixed(1))}</span>
        ))}
        <svg aria-hidden="true" viewBox="0 0 1000 200" preserveAspectRatio="none">
          <defs>
            <linearGradient id={id + "-shade"} x2="0" y2="1">
              <stop stopColor="#147875" stopOpacity=".28" />
              <stop offset="1" stopColor="#147875" stopOpacity=".025" />
            </linearGradient>
            {gradient && (
              <linearGradient id={id + "-colors"} gradientUnits="userSpaceOnUse" x1="0" x2="1000">
                {gradient.map(({ nm, color }) => (
                  <stop key={nm} offset={(nm - min) / span} stopColor={color} />
                ))}
              </linearGradient>
            )}
            {live && (
              <clipPath id={id}>
                <rect x={reverse ? px(cursor) : 0} width={reverse ? 1000 - px(cursor) : px(cursor)} height="200" />
              </clipPath>
            )}
          </defs>
          <g stroke="#ded7cb" strokeDasharray="3 4">
            {ticks.map(t => <path key={t} d={`M0 ${200*t}h1000`} vectorEffect="non-scaling-stroke" />)}
            {xTicks.map(t => <path key={t} d={`M${1000*t} 0v200`} vectorEffect="non-scaling-stroke" />)}
          </g>
          {series.map(({ name, data, color }) => {
            const points = new Array(x.length);
            for (let i = 0; i < x.length; i++) points[i] = `${px(i).toFixed(2)},${py(data[i]).toFixed(2)}`;
            const line = "M" + points.join(" ");
            return (
              <g key={name} className={live ? undefined : "ftir-spectrum-line"} stroke={gradient ? `url(#${id}-colors)` : color} strokeWidth={live ? 1.65 : 2.1} strokeLinejoin="round" fill="none">
                {!live && <path d={`${line} L${px(x.length - 1)} 200 H${px(0)}Z`} stroke="none" fill={gradient ? `url(#${id}-colors)` : `url(#${id}-shade)`} fillOpacity={gradient ? .2 : 1} />}
                {live && <path d={line} opacity=".38" vectorEffect="non-scaling-stroke" />}
                <path d={line} clipPath={live ? `url(#${id})` : undefined} vectorEffect="non-scaling-stroke" />
              </g>
            );
          })}
        </svg>
        {live && (
          <span className="ftir-cursor" style={{ left: `${px(cursor) / 10}%` }}>
            {series.map(s => <i key={s.name} style={{ top: `${py(s.data[cursor]) / 2}%`, background: s.color }} />)}
          </span>
        )}
        {focus !== null && (
          <div className="ftir-probe" style={{ left: `${px(focus) / 10}%` }}>
            <div style={px(focus) > 500 ? { right: 6 } : { left: 6 }}>
              {x[focus].toFixed(2)} {unit}
              {series.map(s => <span key={s.name}>{s.name} {s.data[focus].toFixed(4)}</span>)}
            </div>
          </div>
        )}
      </div>
      <p>{axis} ({unit})</p>
    </div>
  );
}
