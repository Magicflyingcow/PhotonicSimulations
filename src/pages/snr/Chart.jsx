import React, { useMemo, useRef, useState } from "react";

export function format(value) {
  return Number(value.toPrecision(5)).toLocaleString("en-GB", { maximumFractionDigits: 4 });
}

function tick(n) {
  const magnitude = Math.abs(n);
  if (magnitude >= 1e6) return format(n / 1e6) + "M";
  if (magnitude >= 1e3) return format(n / 1e3) + "k";
  if (magnitude > 0 && magnitude < .001) return n.toExponential(0);
  return format(n);
}

function extent(series, key, start, end) {
  let lo = 0, hi = 0;
  for (const line of series) {
    for (let i = start; i < end; i++) {
      const value = line[key][i];
      lo = Math.min(value, lo);
      hi = Math.max(value, hi);
    }
  }
  if (key === "cumulative" && start > 0) {
    for (const line of series) {
      lo = Math.min(lo, line[key][start - 1]);
      hi = Math.max(hi, line[key][start - 1]);
    }
  }
  const target = (hi - lo || 1) / 4;
  const power = 10 ** Math.floor(Math.log10(target));
  const step = [1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10].find(n => n * power >= target) * power;
  // Keep small negative fluctuations visible without losing a full grid row.
  const first = lo < 0 && lo > -step * .25 ? 0 : Math.floor(lo / step);
  const bottom = Math.min(lo / step, first);
  const low = bottom < first ? Math.min(-.15, bottom) : bottom;
  const count = Math.max(1, Math.ceil(hi / step) - first);
  return {
    ticks: Array.from({ length: count + 1 }, (_, i) => (first + i) * step),
    y: value => 100 * (1 - (value / step - low) / (count + first - low)),
  };
}

export function Legend({ series, hidden, setHidden }) {
  return (
    <div className="snr-key" role="group" aria-label="Visible curves">
      {series.map(({ label, color }) => (
        <button key={label} style={{ "--series": color }} aria-pressed={!hidden.includes(label)}
          disabled={!hidden.includes(label) && series.filter(s => !hidden.includes(s.label)).length === 1}
          onClick={() => setHidden(hidden.includes(label)
            ? hidden.filter(name => name !== label)
            : [...hidden, label])}>
          {label}
        </button>
      ))}
    </div>
  );
}

function Curves({ series, start, end, field, scale, comparison }) {
  const count = end - start;
  const cumulative = field === "cumulative";
  const x = i => comparison ? 1000 * (i - start) / (count - 1)
    : 1000 * (i - start + (cumulative ? 1 : .5)) / count;
  const base = scale.y(0) * 2;
  return (
    <svg viewBox="0 0 1000 200" preserveAspectRatio="none" aria-hidden="true">
      <path d={`M0 ${base}h1000`} stroke="currentColor" opacity=".4" />
      {series.map(line => {
        const bars = !cumulative && line.bars;
        let path = "";
        if (cumulative) path = `M0 ${scale.y(start ? line[field][start - 1] : 0) * 2}`;
        for (let i = start; i < end; i++) {
          const y = (scale.y(line[field][i]) * 2).toFixed(3);
          const at = x(i).toFixed(3);
          path += bars ? `M${at} ${base}V${y}` : `${path ? "L" : "M"}${at} ${y}`;
        }
        return (
          <g key={line.label} stroke={line.color} fill="none">
            {cumulative && line.bars && <path d={path + `L1000 ${base}H0Z`} fill={line.color} opacity=".10" stroke="none" />}
            <path d={path} opacity={bars ? .91 : 1} strokeWidth={bars ? 730 / count : 2.2}
              strokeDasharray={line.dashed ? "5 4" : undefined} strokeLinejoin="round"
              vectorEffect={bars ? "none" : "non-scaling-stroke"} />
          </g>
        );
      })}
    </svg>
  );
}

function Cursor({ series, scale, field, start, end, index, playhead, comparison }) {
  if (playhead == null && index === null) return null;
  const at = index ?? start + Math.floor(playhead * (end - start));
  const offset = field === "cumulative" ? 1 : .5;
  const left = comparison ? (at - start) / (end - start - 1) : (at - start + offset) / (end - start);
  return (
    <div className="snr-cursor" style={{ left: left * 100 + "%" }} data-hover={index !== null}>
      {series.map(line => (
        <i key={line.label} style={{ top: scale.y(line[field][at]) + "%", background: line.color }} />
      ))}
    </div>
  );
}

export function Chart({ title, series, field = "values", start, end, xLabel, index, setIndex,
  onZoom, playhead, comparison = false, pointLabel }) {
  const drag = useRef(null);
  const [region, setRegion] = useState(null);
  const scale = useMemo(() => extent(series, field, start, end), [series, field, start, end]);
  const curves = useMemo(() => <Curves {...{ series, start, end, field, scale, comparison }} />,
    [series, start, end, field, scale, comparison]);
  const position = event => {
    const rect = event.currentTarget.getBoundingClientRect();
    const fraction = (event.clientX - rect.left) / rect.width;
    return Math.max(start, Math.min(end - 1, start + Math.floor(fraction * (end - start))));
  };
  function inspect(event) {
    const at = position(event);
    setIndex(at);
    if (onZoom && drag.current !== null) {
      setRegion([Math.min(at, drag.current), Math.max(at, drag.current) + 1]);
    }
  }
  function release() {
    if (region && region[1] - region[0] >= 4) {
      setIndex(null);
      onZoom(region);
    }
    setRegion(null);
    drag.current = null;
  }
  function clear() {
    setIndex(null);
    setRegion(null);
    drag.current = null;
  }
  function onKeyDown(event) {
    const at = index ?? start;
    if (event.key === "ArrowRight") setIndex(Math.min(at + 1, end - 1));
    else if (event.key === "ArrowLeft") setIndex(Math.max(at - 1, start));
    else if (event.key === "Home") setIndex(start);
    else if (event.key === "End") setIndex(end - 1);
    else if (event.key === "Escape") clear();
    else return;
    event.preventDefault();
  }
  const readout = index === null ? "" : series.map(s => s.label + " " + format(s[field][index])).join(", ");
  return (
    <div className="snr-chart">
      <div className="snr-chart-name">{title}</div>
      <div className="snr-graph" role="slider" aria-label={title} tabIndex={0} aria-valuemin={start}
        aria-valuemax={end - 1} aria-valuenow={index ?? start} aria-valuetext={index === null ? "Use arrow keys to inspect" : pointLabel(index) + ", " + readout}
        onPointerMove={inspect} onPointerDown={e => {
          if (!e.isPrimary || e.button !== 0) return;
          e.currentTarget.setPointerCapture(e.pointerId);
          drag.current = position(e);
          setIndex(drag.current);
        }}
        onPointerUp={release} onPointerCancel={clear} onPointerLeave={e => { if (e.pointerType === "mouse") clear(); }}
        onKeyDown={onKeyDown} onBlur={clear}>
        {scale.ticks.map((n, i) => (
          <span key={i} className="snr-h" style={{ top: scale.y(n) + "%" }}><b>{tick(n)}</b></span>
        ))}
        {[0, .25, .5, .75, 1].map(f => (
          <span key={f} className="snr-v" data-at={f} style={{ left: f * 100 + "%" }}><b>{xLabel(f)}</b></span>
        ))}
        {curves}
        {series.map(line => line.mark && (
          <i className="snr-point" key={line.label} style={{ background: line.color,
            left: line.mark.position * 100 + "%", top: scale.y(line.mark.value) + "%" }} />
        ))}
        {region && <span className="snr-region" style={{ left: (region[0] - start) / (end - start) * 100 + "%",
          width: (region[1] - region[0]) / (end - start) * 100 + "%" }} />}
        <Cursor {...{ series, scale, field, start, end, index, playhead, comparison }} />
        {index !== null && !region && (
          <div className="snr-tip" style={{ left: (index - start) / (end - start) * 100 + "%" }}
            data-right={index >= (start + end) / 2}>
            <strong>{pointLabel(index)}</strong>
            {series.map(s => <span key={s.label}>{s.label} <b>{format(s[field][index])}</b></span>)}
          </div>
        )}
      </div>
    </div>
  );
}
