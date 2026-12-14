import React from "react";

export default function Range({ label, value, onChange, min, max, step = 1, digits = 0, unit = "", scale = 1, format }) {
  const display = format ? format(value) : (value * scale).toFixed(digits) + unit;
  return (
    <label className="ftir-range">
      <span>{label}</span>
      <span className="ftir-value">{display}</span>
      <input type="range" aria-label={label} aria-valuetext={display} min={min} max={max} step={step}
        value={value} onChange={event => onChange(event.target.valueAsNumber)}
        style={{ "--progress": `${100 * (value - min) / (max - min)}%` }} />
    </label>
  );
}
