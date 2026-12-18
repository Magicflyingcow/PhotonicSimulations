// Representative silicon photodiode and transimpedance amplifier at 25 °C.
// One-sided, input-referred noise densities. Use SI internally and µA at
// the interface with the optical model. The mean dark offset is calibrated out.
// https://hub.hamamatsu.com/us/en/technical-notes/detector-selection/guide-to-detector-selection.html
const q = 1.602176634e-19;
const k = 1.380649e-23;
const kelvin = 298.15;
const dark = 30e-12;
const shunt = 1e9;
const amplifier = 3e-15; // equivalent white input noise, A/√Hz

export const integrationTimes = [.25, 1, 2.5]; // ms per LED, 3 exposures per 10 ms frame
export const defaultIntegration = 1;

export function receiver(integrationMs, separation) {
  // Choose a fixed gain for the entire record, allowing headroom for the
  // brightest LED. The receiver uses the same gain for all three channels.
  const feedback = separation == null ? 330e3 : separation < 16 ? 10e6 : 100e6;
  if (integrationMs !== 0 && !integrationTimes.includes(integrationMs)) {
    throw new RangeError("Unsupported LED integration time");
  }
  // An average over a rectangular gate of duration T has ENBW 1/(2T).
  const bandwidth = integrationMs ? 500 / integrationMs : 0;
  const thermal = 4 * k * kelvin * (1 / shunt + 1 / feedback);
  const floor = 2 * q * dark + thermal + amplifier ** 2;
  function rms(signal) {
    return 1e6 * Math.sqrt(bandwidth * (2 * q * Math.max(0, signal) * 1e-6 + floor));
  }
  return { bandwidth, feedback, rms };
}

// Seeded Box–Muller samples keep replay, seeking and comparisons repeatable.
// Even 30 pA of dark current yields >46,000 electrons in the shortest gate,
// so the Gaussian approximation to shot noise is appropriate here.
export function readout(detector) {
  if (!detector.bandwidth) return value => value;
  let state = 39125;
  function uniform() {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return (state + .5) / 4294967296;
  }
  return signal => {
    const z = Math.sqrt(-2 * Math.log(uniform())) * Math.cos(2 * Math.PI * uniform());
    // Dark-subtracted samples can go negative. Clipping would bias weak signals.
    return signal + detector.rms(signal) * z;
  };
}
