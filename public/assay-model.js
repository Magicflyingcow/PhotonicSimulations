// Weak-light counting at an effective 430 nm. See the in-page references for
// the flash envelope, typical dark rates and the efficiency approximations.
const energy = 6.62607015e-34 * 299792458 / 430e-9;
const pmtEfficiency = (at400, at500) => (.7 * at400 + .3 * at500) * energy / 1e-12;

export const detectors = [
  { id: "H10682-110", type: "PMT", aperture: 8, pde: pmtEfficiency(490000, 370000), dark: 50, color: "#11685f" },
  { id: "H10682-210", type: "PMT", aperture: 8, pde: pmtEfficiency(610000, 460000), dark: 50, color: "#a4462e" },
  { id: "C16531-050GD", type: "SPAD", aperture: .05, pde: .32, dark: 20, color: "#514580" },
  { id: "C16531-100GD", type: "SPAD", aperture: .1, pde: .32, dark: 150, color: "#246994" },
  // The centered light disk never exceeds the 3 mm width of this square SiPM.
  { id: "S13360-3050CS", type: "SiPM", aperture: 3, pde: .39, dark: 500000, color: "#946318" },
];

export const binSeconds = .02;
export const bins = 100;
const rise = .10, decay = .55;
const combined = 1 / (1 / rise + 1 / decay);

// Integrate (1 − exp(−t/rise)) exp(−t/decay) exactly. Moving the gate
// changes the collected light, never the normalization of the original flash.
function integral(t) {
  return -decay * Math.expm1(-t / decay) + combined * Math.expm1(-t / combined);
}

export function fraction(first, end) {
  return (integral(end * binSeconds) - integral(first * binSeconds)) / integral(bins * binSeconds);
}

export function measure(detector, { photons, blank, background, diameter, first, end }) {
  const capture = diameter ? Math.min(1, (detector.aperture / diameter) ** 2) : 1;
  const efficiency = capture * detector.pde;
  const duration = (end - first) * binSeconds;
  const light = fraction(first, end) * efficiency;
  const net = photons * light;
  const optical = blank * light + background * duration * efficiency;
  const dark = detector.dark * duration;
  // Independent equal-duration sample and blank readings each contain
  // optical background and dark events. Subtract their means, add variances.
  const noise = Math.sqrt(net + 2 * (optical + dark));
  return { detector, capture, net, optical, dark, noise, snr: noise ? net / noise : 0 };
}

// Poisson samples for the illustrative trace only. Above 64 expected counts
// use the same rounded Gaussian approximation as the scanning simulation.
function poisson(mean, random) {
  if (mean > 64) {
    const normal = Math.sqrt(-2 * Math.log(1 - random())) * Math.cos(2 * Math.PI * random());
    return Math.max(0, Math.round(mean + Math.sqrt(mean) * normal));
  }
  const limit = Math.exp(-mean);
  let n = 0, product = 1;
  while (product > limit) {
    n++;
    product *= random();
  }
  return Math.max(0, n - 1);
}

export function recordFlash(detector, options, random = Math.random) {
  return Array.from({length: bins}, (_, first) => {
    const { net, optical, dark } = measure(detector, {...options, first, end: first + 1});
    const blank = poisson(optical + dark, random);
    const sample = poisson(net + optical + dark, random);
    return { sample, blank, expected: net, observed: sample - blank };
  });
}
