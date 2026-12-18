import React, { memo, useMemo } from "react";
import { channels, duration, gripStart, gripEnd, hz, indexAt } from "./model";

const windowSize = 6 * hz;
const clamp = value => Math.max(0, Math.min(100, value));
function polyline(values, low, high, step = 1) {
  const points = [];
  for (let i = 0; i < values.length; i += step) {
    const y = clamp(100 * (high - values[i]) / (high - low));
    points.push(`${(500 * i / (values.length - 1)).toFixed(2)},${y.toFixed(2)}`);
  }
  return points.join(" ");
}

function GripBand() {
  return <div className="nir-band" style={{ left: gripStart / duration * 100 + "%", width: (gripEnd - gripStart) / duration * 100 + "%" }} />;
}

function ChannelPlot({ data, index, channel, mode, scale, unit }) {
  const { colour, nm } = channels[channel];
  const relative = mode === "Pulse", full = mode === "Trend";
  const start = full ? indexAt(0) : index - windowSize;
  const end = full ? indexAt(duration) : index;
  const samples = mode === "Current" ? data.samples : data.result;
  const field = full ? "average" : relative ? "relative" : "current";
  const { points, low, high } = useMemo(() => {
    const values = samples.slice(start, end + 1).map(point => point[field][channel] * scale);
    const min = Math.min(...values), max = Math.max(...values);
    const margin = relative ? .4 : data.probe ? Math.max((max - min) * .1, max * .003) : .025;
    const low = min - margin, high = max + margin;
    return { points: polyline(values, low, high, full ? 10 : 1), low, high };
  }, [samples, field, start, end, channel, relative, full, scale, data.probe]);
  function format(v) {
    if (relative) return v.toFixed(1);
    if (!data.probe) return v.toFixed(2);
    if (Math.abs(v) < 1) return v.toFixed(3);
    return Math.abs(v) >= 1000 ? v.toFixed(0) : v.toPrecision(4);
  }
  const value = samples[index][field][channel] * scale;
  const dc = data.result[index].average[channel];
  const rms = data.detector.rms(dc);
  const position = (index - start) / (end - start) * 100 + "%";
  return (
    <div className="nir-channel" style={{ "--wave": colour, "--time": position }}>
      <div className="ftir-row">
        <span><i />{nm} nm</span>
        {mode === "Current" && (
          <span className="nir-noise">
            {rms > 0 ? <>
              <span>{(rms * 1e6).toPrecision(3)} pA RMS</span>
              DC SNR {Math.round(20 * Math.log10(dc / rms))} dB
            </> : "Noise off"}
          </span>
        )}
        <span className="nir-value">{data.probe && !relative ? format(value) : value.toFixed(relative ? 2 : 3)} {unit}</span>
      </div>
      <div className="nir-plot">
        <span className="nir-high">{format(high)}</span>
        <span className="nir-low">{format(low)}</span>
        {full && <GripBand />}
        <svg viewBox="0 0 500 100" preserveAspectRatio="none" role="img"
          aria-label={`${nm} nm, ${full ? "60-second trend" : "last six seconds"}, ${format(low)} to ${format(high)} ${unit}`}>
          {full && <polyline points={points} fill="none" stroke={colour} strokeOpacity=".45" strokeDasharray="4 3" strokeWidth="1.6" vectorEffect="non-scaling-stroke" />}
          <polyline className="nir-estimated" points={points} fill="none" stroke={colour} strokeWidth="1.8" vectorEffect="non-scaling-stroke" />
        </svg>
        {full && <span className="nir-cursor" />}
        {!full && channel === 1 && data.beats.filter(b => b.index >= start && b.detected <= index).map(b =>
          <span key={b.index} className="nir-beat" style={{ left: (b.index - start) / windowSize * 100 + "%" }} />)}
        <i className="nir-tip" style={{ left: position, top: 100 * (high - value) / (high - low) + "%" }} />
      </div>
    </div>
  );
}

export function Signals({ data, index, mode, setMode }) {
  const full = mode === "Trend";
  // Keep the same units for all channels throughout a recording.
  const scale = mode === "Pulse" || !data.probe ? 1 : data.probe.separation < 24 ? 1e3 : 1e6;
  const unit = mode === "Pulse" ? "%" : scale === 1 ? "µA" : scale === 1e3 ? "nA" : "pA";
  const captions = { Current: `Photodiode current · ${unit}`, Pulse: "Change from 1 s mean", Trend: `1 s mean current · ${unit}` };
  return (
    <section className="ftir-panel nir-signals">
      <div className="nir-head ftir-row">
        <h2>{data.probe ? "Reflected light" : "Transmitted light"}</h2>
        <div className="nir-switch" role="group" aria-label="Photodiode signal">
          {Object.keys(captions).map(key => (
            <button key={key} aria-pressed={mode === key} onClick={() => setMode(key)}>{key}</button>
          ))}
        </div>
      </div>
      <div className="nir-traces">
        {channels.map(({ nm }, i) => <ChannelPlot key={nm} data={data} index={index} channel={i} mode={mode} scale={scale} unit={unit} />)}
        <div className="nir-axis">
          {(full ? ["0", "20", "40", "60 s"] : ["−6 s", "−4 s", "−2 s", "Now"]).map(label => <span key={label}>{label}</span>)}
        </div>
      </div>
      <div className="ftir-row nir-caption">
        <span>{captions[mode]}</span>
        {full ? <span>Shaded grip phase</span> : <span><i className="nir-triangle" />Detected beats</span>}
      </div>
    </section>
  );
}

const TrendLines = memo(function TrendLines({ data, metric, low, high, colour }) {
  const input = metric === "bpm" ? "rate" : "saturation";
  const inputY = data.samples.slice(indexAt(0)).map(s => s[input]);
  const measuredY = data.result.slice(indexAt(0)).map(s => s[metric]);
  return (
    <>
      <GripBand />
      <svg viewBox="0 0 500 100" preserveAspectRatio="none" aria-hidden="true">
        <polyline fill="none" stroke="#697786" strokeWidth="1.6" strokeDasharray="4 4" vectorEffect="non-scaling-stroke"
          points={polyline(inputY, low, high, 10)} />
        <polyline className="nir-estimated" fill="none" stroke={colour} strokeWidth="2" vectorEffect="non-scaling-stroke"
          points={polyline(measuredY, low, high, 10)} />
      </svg>
    </>
  );
});

export function Trend({ data, index, metric, seek }) {
  const heart = metric === "bpm";
  const { t, rate, saturation } = data.samples[index];
  const { interval, oxy, deoxy } = data.result[index];
  const value = data.result[index][metric];
  const high = heart ? 145 : 85, low = heart ? 40 : 30;
  const colour = heart ? "#bd2441" : "#006f79";
  const name = heart ? "Heart rate" : "Tissue oxygenation";
  const position = 100 * t / duration + "%";
  function pick(e) {
    const box = e.currentTarget.getBoundingClientRect();
    seek(duration * (e.clientX - box.left) / box.width);
  }
  return (
    <section className="ftir-panel nir-trend" style={{ "--wave": colour, "--time": position }}>
      <div className="nir-head ftir-row">
        <h2>{name}</h2>
        <output>{value === null ? "—" : value.toFixed(heart ? 0 : 1)} <small>{heart ? "bpm" : "%"}</small></output>
      </div>
      <div className="nir-key ftir-row">
        <span>Estimate</span>
        <span>Input {heart ? rate.toFixed(0) + " bpm" : saturation.toFixed(1) + "%"}</span>
      </div>
      <div className="nir-plot" role="slider" tabIndex={0} aria-label={name + " timeline"} aria-valuemin={0}
        aria-valuemax={duration} aria-valuenow={+t.toFixed(2)} aria-valuetext={t.toFixed(1) + " seconds"}
        onPointerDown={e => { e.currentTarget.setPointerCapture(e.pointerId); pick(e); }}
        onPointerMove={e => { if (e.currentTarget.hasPointerCapture(e.pointerId)) pick(e); }}
        onKeyDown={e => {
          const keys = { Home: 0, End: duration, ArrowLeft: t - 1, ArrowRight: t + 1 };
          if (Object.hasOwn(keys, e.key)) { e.preventDefault(); seek(keys[e.key]); }
        }}>
        <span className="nir-high">{high}</span><span className="nir-low">{low}</span>
        <TrendLines data={data} metric={metric} low={low} high={high} colour={colour} />
        <span className="nir-cursor" />
        {value !== null && <i className="nir-tip" style={{ top: clamp(100 * (high - value) / (high - low)) + "%" }} />}
        <div className="nir-axis"><span>0</span><span>15</span><span>30</span><span>45</span><span>60 s</span></div>
      </div>
      <div className="nir-caption ftir-row">
        {heart ? <>
          <span>Mean beat interval</span><span>{interval ? (1000 * interval).toFixed(0) + " ms" : "—"}</span>
        </> : <>
          <span>HbO₂ {oxy.toFixed(1)} µM</span><span>HHb {deoxy.toFixed(1)} µM</span>
        </>}
      </div>
    </section>
  );
}
