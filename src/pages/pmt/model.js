export const sampleRate = 240;
export const photonTravel = 0.35;
export const transit = 0.22;
export const maxWindow = 8;
export const maxFlux = 500_000;

export const defaults = {
  flux: 5, qe: .25, darkRate: 0, noise: .02, gain: .5,
  rise: .01, fall: .06, window: 3, threshold: .2, width: 50, deadTime: 100,
};

const delaySlots = Math.ceil((photonTravel + transit) * sampleRate) + 2;

export function createDetector() {
  return {
    time: 0, tick: 0, rise: 0, fall: 0, above: false, ready: 0, total: 0,
    history: [], triggers: [], tracks: [], nextTrack: 0,
    pending: Array.from({ length: delaySlots }, () => ({ rise: 0, fall: 0 })),
  };
}

// A pulse contributes A(exp(-t/fall) − exp(-t/rise)). Accumulate both
// exponentials at the first sample after arrival. The delay buffer then
// depends on the transit time alone, even at 500,000 photons per second.
export function schedulePulse(state, arrival, amplitude, settings) {
  const tick = Math.ceil(arrival * sampleRate);
  const age = tick / sampleRate - arrival;
  const slot = state.pending[tick % delaySlots];
  slot.rise += amplitude * Math.exp(-age / settings.rise);
  slot.fall += amplitude * Math.exp(-age / settings.fall);
}

function emit(state, p, rate, dark, random) {
  if (!rate) return;
  // Independent Poisson arrivals within this sample interval. The pending
  // pulse keeps the gain and detection decision from the moment of emission.
  const end = state.tick / sampleRate;
  let time = (state.tick - 1) / sampleRate;
  while (true) {
    const u = random();
    if (u === 0) break;
    time -= Math.log1p(-u) / rate;
    if (time >= end) break;
    const detected = dark || random() < p.qe;
    const arrival = time + (dark ? 0 : photonTravel) + transit;
    if (detected) {
      const amplitude = p.gain * (.85 + .3 * random()) * (dark ? .9 : 1);
      schedulePulse(state, arrival, amplitude, p);
    }
    // Thin the illustration only. Every detected event reaches the scope.
    if (time >= state.nextTrack) {
      state.tracks.push({ time, arrival, detected, dark });
      state.nextTrack = time + .035;
    }
  }
}

export function sampleDetector(state, settings, random = Math.random) {
  state.tick++;
  const t = state.tick / sampleRate;
  emit(state, settings, settings.flux, false, random);
  emit(state, settings, settings.darkRate, true, random);
  const slot = state.pending[state.tick % delaySlots];
  state.rise = state.rise * Math.exp(-1 / (sampleRate * settings.rise)) + slot.rise;
  state.fall = state.fall * Math.exp(-1 / (sampleRate * settings.fall)) + slot.fall;
  slot.rise = slot.fall = 0;
  const voltage = state.fall - state.rise + (random() * 2 - 1) * settings.noise;
  const above = voltage >= settings.threshold;
  if (above && !state.above && t >= state.ready) {
    // Store exact edges so even a 1 ms output is visible at 240 samples/s.
    state.triggers.push({ start: t, end: t + settings.width / 1000 });
    state.ready = t + settings.deadTime / 1000;
    state.total++;
  }
  state.above = above;
  state.history.push(voltage);
  if (state.history.length > maxWindow * sampleRate + 1) state.history.shift();
  while (state.triggers.length && state.triggers[0].end < t - maxWindow) state.triggers.shift();
}

export function advance(state, seconds, settings, random = Math.random) {
  state.time += seconds;
  while (state.tick < Math.floor(state.time * sampleRate)) sampleDetector(state, settings, random);
  state.tracks = state.tracks.filter(track => track.arrival + .06 > state.time);
}

export function countRate(state) {
  return state.triggers.filter(event => event.start > state.time - 1).length;
}

// Start with a reproducible full sweep, including when motion is reduced.
// Subsequent acquisitions use live random arrivals. Reset clears the sweep.
export function firstSweep() {
  const state = createDetector();
  let seed = 13;
  advance(state, defaults.window + photonTravel + transit, defaults, () => {
    seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
    return seed / 2 ** 32;
  });
  return state;
}
