import React from "react";
import { timeLabel, timing } from "./model";

function PulseTrace({ pulses, duration, resolution }) {
  const x = time => time * 1000 / duration;
  // Widths are schematic. Align the threshold crossing and the rising
  // digital edge with the arrival time. Keep the recovery intervals to scale.
  const shape = "c5 0 6 0 9 22 s6 34 10 0 q3 -22 10 -22";
  let input = "M0 12";
  let output = "M0 111";
  const width = Math.max(6, Math.min(x(resolution) * .45, 18));
  for (const pulse of pulses) {
    const at = x(pulse.time);
    input += ` H${at - 9} ${shape}`;
    if (pulse.counted) output += ` H${at}V78h${width}V111`;
  }
  return (
    <svg className="lin-trace" viewBox="0 0 1000 120" preserveAspectRatio="none" aria-hidden="true">
      {pulses.filter(p => p.counted).map(p => (
        <rect key={p.time} x={x(p.time)} y="0" width={x(resolution)} height="120"
          fill="var(--accent)" fillOpacity=".13" />
      ))}
      <path className="lin-threshold" d="M0 34H1000" strokeDasharray="5 4" />
      <path d={input + " H1000"} />
      <path d={output + " H1000"} fill="var(--lin-green)" fillOpacity=".15" />
      {pulses.filter(p => !p.counted).map(p => (
        <path key={p.time} className="lin-missed"
          d={`M${x(p.time) - 9} 12 ${shape}`} />
      ))}
    </svg>
  );
}

export default function PulseTiming({ rate, resolution, pair, setPair, running }) {
  const trace = timing(rate, resolution, pair);
  const { pulses, duration, interval, counts } = trace;
  return (
    <section className="lin-timing ftir-panel" aria-label="Example pulse timing" data-running={running}>
      <div className="ftir-row lin-timing-head">
        <h2>Pulse timing</h2>
        <div className="lin-switch" role="group" aria-label="Pulse example">
          <button aria-pressed={!pair} onClick={() => setPair(false)}>Train</button>
          <button aria-pressed={pair} onClick={() => setPair(true)}>Pair</button>
        </div>
        <div className="lin-key"><span>Counted</span><span>Missed</span><span>Dead time · {resolution} ns</span></div>
      </div>
      <div className="lin-scope">
        <div className="lin-labels"><span>PMT</span><small>LLD</small><span>Circuit</span></div>
        <div className="lin-window">
          <div className="lin-screen" key={String(pair)} role="img"
            aria-label={`${pulses.length} PMT pulses in ${timeLabel(duration)}, ${counts} counted, ${pulses.length - counts} missed`}>
            <PulseTrace {...trace} resolution={resolution} />
            {pulses.map((pulse, index) => (
              <span key={index} className="lin-event" data-counted={pulse.counted}
                aria-hidden="true" style={{ left: pulse.time / duration * 100 + "%",
                  animationDelay: (pulse.time / duration - 1) * 5 + "s" }} />
            ))}
            <div className="lin-scan" />
          </div>
          {[0, .25, .5, .75, 1].map(f => (
            <span key={f} style={{ left: f * 100 + "%" }}>{timeLabel(duration * f)}</span>
          ))}
        </div>
      </div>
      <div className="ftir-row lin-caption">
        <span>{pair ? "Pair spacing" : "Mean interval"} · {timeLabel(interval)}</span>
        <strong>{pulses.length} pulses → {counts} {counts === 1 ? "count" : "counts"}</strong>
      </div>
    </section>
  );
}
