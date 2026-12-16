import React, { useId, useMemo, useState } from "react";
import { maxRate, minRate, percent, positionOf, rateAt, rateLabel, response } from "./model";

const ticks = [0, 1, 2, 3, 4, 5];
const decades = ["1k", "10k", "100k", "1M", "10M", "100M"];
const samples = Array.from({ length: 201 }, (_, i) => i / 200);

function coordinates(fraction, resolution, log) {
  const rate = rateAt(fraction, log);
  const { measured, deviation } = response(rate, resolution);
  return { x: fraction * 100, y: log ? -deviation : 100 * (1 - measured / maxRate) };
}

function Curves({ log, resolution }) {
  const stripe = useId();
  const points = useMemo(() => samples.map(f => coordinates(f, resolution, log)), [resolution, log]);
  const path = "M" + points.map(({ x, y }) => x + "," + y).join(" L");
  const gap = path + ` L100,0 L0,${log ? 0 : 100} Z`;
  return (
    <div className="lin-curves" aria-hidden="true">
      <svg width="100%" height="100%" viewBox="0 0 100 100" preserveAspectRatio="none">
        <defs>
          <pattern id={stripe} patternUnits="userSpaceOnUse" width="1.3" height="100">
            <path d="M0 0V100" stroke="currentColor" strokeOpacity=".24" strokeWidth=".4" />
          </pattern>
        </defs>
        <path d={gap} fill="currentColor" fillOpacity=".06" />
        <path d={gap} fill={`url(#${stripe})`} />
        <path d={`M0,${log ? 0 : 100} L100,0`} fill="none" stroke="currentColor"
          strokeWidth="2" strokeDasharray="7 5" vectorEffect="non-scaling-stroke" />
        <path d={path} fill="none" stroke="currentColor" strokeWidth="3"
          vectorEffect="non-scaling-stroke" strokeLinejoin="round" />
      </svg>
      {points.map(({ x, y }, i) => i % 10 === 0 &&
        <i key={i} style={{ left: x + "%", top: y + "%" }} />)}
    </div>
  );
}

function Plot({ rate, resolution, log, changeRate }) {
  const [probe, setProbe] = useState(null);
  const selected = coordinates(positionOf(rate, log), resolution, log);
  const { measured, deviation } = response(rate, resolution);
  const labelTop = log
    ? `min(${selected.y}%, 100% - 44px)`
    : Math.min(selected.y - 9, Math.max(32, 70 - selected.x)) + "%";
  const inspected = probe === null ? null : response(probe, resolution);

  function pick(event, commit) {
    const rect = event.currentTarget.getBoundingClientRect();
    const fraction = (event.clientX - rect.left) / rect.width;
    const next = Math.max(minRate, Math.round(rateAt(fraction, log)));
    if (commit) changeRate(next);
    setProbe(event.pointerType === "mouse" && !commit ? next : null);
  }

  return (
    <div className="lin-axes">
      <div className="lin-axis-name">{log ? "Deviation (%)" : "Output (Mcps)"}</div>
      <div className="lin-plot" role="slider" tabIndex={0} aria-label="Input rate on chart"
        aria-valuemin={minRate} aria-valuemax={maxRate} aria-valuenow={rate} aria-valuetext={rateLabel(rate)}
        onKeyDown={event => {
          const steps = { ArrowLeft: -1, ArrowDown: -1, ArrowRight: 1, ArrowUp: 1 };
          if (event.key === "Home") changeRate(minRate);
          else if (event.key === "End") changeRate(maxRate);
          else if (steps[event.key]) {
            const fraction = positionOf(rate, log) + steps[event.key] * (event.shiftKey ? .1 : .01);
            changeRate(Math.max(minRate, Math.round(rateAt(fraction, log))));
          } else return;
          setProbe(null);
          event.preventDefault();
        }}
        onPointerDown={event => {
          if (event.isPrimary && event.button === 0) {
            event.currentTarget.setPointerCapture(event.pointerId);
            pick(event, true);
          }
        }}
        onPointerMove={event => {
          if (event.isPrimary) pick(event, event.currentTarget.hasPointerCapture(event.pointerId));
        }}
        onPointerLeave={() => setProbe(null)} onPointerCancel={() => setProbe(null)}>
        {ticks.map(i => <React.Fragment key={i}>
          <span className="lin-y" style={{ top: i * 20 + "%" }}>{log ? -i * 20 : 100 - i * 20}</span>
          <span className="lin-x" style={{ left: i * 20 + "%" }}>{log ? decades[i] : i * 20}</span>
        </React.Fragment>)}
        <Curves key={String(log)} log={log} resolution={resolution} />
        <div className="lin-selected" style={{ left: selected.x + "%" }}>
          <i style={{ top: selected.y + "%" }} />
          {!inspected && <b style={{ top: labelTop }}
            data-left={selected.x > 50} data-below={log}>
            {log ? percent(deviation) : rateLabel(measured)}
          </b>}
        </div>
        {inspected && <div className="lin-probe" style={{ left: positionOf(probe, log) * 100 + "%" }}>
          <div data-left={positionOf(probe, log) > .5}>
            <strong>{rateLabel(probe)}</strong>
            <span>Out {rateLabel(inspected.measured)}</span>
            <span>Corr. {rateLabel(inspected.corrected)}</span>
            <span>{percent(inspected.deviation)}</span>
          </div>
        </div>}
      </div>
      <div className="lin-axis-name">{log ? "Input (cps) · log scale" : "Input (Mcps)"}</div>
    </div>
  );
}

function Rate({ value }) {
  const [number, unit] = rateLabel(value).split(" ");
  return <>{number} <span>{unit}</span></>;
}

export default function ResponsePlot({ rate, resolution, result, log, setLog, changeRate }) {
  return (
    <section className="ftir-panel lin-response" aria-label="Linearity chart">
      <div className="lin-paper">
        <div className="ftir-row lin-chart-head">
          <div className="lin-key"><span>Measured</span><span>Corrected</span></div>
          <div className="lin-switch" role="group" aria-label="Chart view">
            <button aria-pressed={!log} onClick={() => setLog(false)}>Response</button>
            <button aria-pressed={log} onClick={() => setLog(true)}>Deviation</button>
          </div>
        </div>
        <Plot {...{ rate, resolution, log, changeRate }} />
      </div>
      <dl className="ftir-metrics">
        <div><dt>PMT input</dt><dd><Rate value={rate} /></dd></div>
        <div><dt>Circuit output</dt><dd><Rate value={result.measured} /></dd></div>
        <div><dt>Deviation</dt><dd>{percent(result.deviation)}</dd></div>
      </dl>
    </section>
  );
}
