import React, { useState } from "react";
import Range from "../../components/InstrumentRange";
import { maxFlux } from "./model";

const panels = ["Detector", "Pulse shape", "Trigger"];
const fluxLabel = exp => Math.round(10 ** exp).toLocaleString("en-US") + " /s";

export default function Controls({ settings, change, speed, setSpeed }) {
  const [panel, setPanel] = useState(panels[0]);
  const field = key => ({ value: settings[key], onChange: value => change(key, value) });

  return (
    <section className="ftir-panel ftir-controls pmt-controls" aria-label="Oscilloscope controls">
      <div className="ftir-tabs" role="group" aria-label="Settings">
        {panels.map(name => <button key={name} type="button" aria-pressed={panel === name}
          onClick={() => setPanel(name)}>{name}</button>)}
      </div>
      <div className="ftir-fields">
        {panel === "Detector" && <>
          <Range label="Photon flux" min={0} max={Math.log10(maxFlux)} step="any"
            value={Math.log10(settings.flux)} format={fluxLabel}
            onChange={v => change("flux", Math.min(maxFlux, 10 ** v))} />
          <Range label="Quantum efficiency" {...field("qe")} min={0} max={1} step={.01} scale={100} unit="%" />
          <Range label="Dark count rate" {...field("darkRate")} min={0} max={500} unit=" cps" />
          <Range label="Dark noise" {...field("noise")} min={0} max={.1} step={.001} digits={3} unit=" V" />
        </>}
        {panel === "Pulse shape" && <>
          <Range label="Gain" {...field("gain")} min={.05} max={2} step={.01} digits={2} unit=" V/pe" />
          <Range label="Rise time" {...field("rise")} min={.001} max={.099} step={.001} scale={1000} unit=" ms" />
          <Range label="Fall time" {...field("fall")} min={.002} max={.1} step={.001} scale={1000} unit=" ms" />
          <p>Gain sets the pulse scale. Rise and fall times shape the leading edge and tail.</p>
        </>}
        {panel === "Trigger" && <>
          <Range label="Threshold voltage" {...field("threshold")} min={0} max={2} step={.01} digits={2} unit=" V" />
          <Range label="TTL pulse width" {...field("width")} min={1} max={500} unit=" ms" />
          <Range label="Dead time" {...field("deadTime")} min={0} max={1000} unit=" ms" />
          <p>A rising crossing triggers a 3.3 V pulse. Crossings during dead time are ignored.</p>
        </>}
        <Range label="Time window" {...field("window")} min={1} max={8} step={.1} digits={1} unit=" s" />
      </div>
      <div className="pmt-speed" role="group" aria-label="Playback speed">
        <span>Playback</span>
        {[.1, .5, 1].map(rate => <button key={rate} type="button" aria-pressed={speed === rate}
          onClick={() => setSpeed(rate)}>{rate}×</button>)}
      </div>
    </section>
  );
}
