export const initialRate = 20e6;
export const initialResolution = 25;
export const minRate = 1e3;
export const maxRate = 1e8;

// Non-paralysable dead time. Rates are in counts per second, times in ns.
export function response(rate, resolutionNs) {
  const tau = resolutionNs * 1e-9;
  const measured = rate / (1 + rate * tau);
  const corrected = measured / (1 - measured * tau);
  const missed = rate - measured;
  return { measured, corrected, missed, deviation: rate === 0 ? 0 : -100 * missed / rate };
}

// Keep the same example pattern while changing the rate. Each unit represents
// one mean inter-arrival time. This short trace is independent of the mean model.
const arrivals = [0.55, 0.91, 2.06, 3.27, 3.61, 4.16, 5.97, 7.3, 7.74, 9.27];

export function resolvePulses(times, resolutionNs) {
  let ready = 0;
  return times.map(time => {
    // Allow round-off at equality when converting a rate to an interval.
    const counted = time >= ready - 4 * Number.EPSILON * ready;
    if (counted) ready = time + resolutionNs;
    return { time, counted };
  });
}

export function timing(rate, resolutionNs, pair) {
  const interval = 1e9 / rate;
  const times = pair ? [interval * 0.4, interval * 1.4] : arrivals.map(n => n * interval);
  // Leave room to see the first recovery window even when the pair is very close.
  const duration = pair ? Math.max(interval * 2, times[0] + resolutionNs * 1.1) : 10 * interval;
  const pulses = resolvePulses(times, resolutionNs);
  return { interval, duration, pulses, counts: pulses.filter(p => p.counted).length };
}

export function rateLabel(rate) {
  const value = Number(rate.toPrecision(4));
  const divisor = value >= 1e6 ? 1e6 : value >= 1e3 ? 1e3 : 1;
  const unit = divisor === 1e6 ? "Mcps" : divisor === 1e3 ? "kcps" : "cps";
  return `${Number((value / divisor).toPrecision(4))} ${unit}`;
}

export function timeLabel(ns) {
  const divisor = ns >= 1e6 ? 1e6 : ns >= 1e3 ? 1e3 : 1;
  const unit = divisor === 1e6 ? "ms" : divisor === 1e3 ? "µs" : "ns";
  return `${Number((ns / divisor).toPrecision(3))} ${unit}`;
}

export function percent(value) {
  return `${Number(value.toPrecision(3))}%`;
}

export function rateAt(fraction, logarithmic) {
  const t = Math.max(0, Math.min(1, fraction));
  return logarithmic ? minRate * (maxRate / minRate) ** t : maxRate * t;
}

export function positionOf(rate, logarithmic) {
  return logarithmic ? Math.log(rate / minRate) / Math.log(maxRate / minRate) : rate / maxRate;
}
