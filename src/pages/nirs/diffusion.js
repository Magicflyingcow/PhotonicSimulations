// Steady-state diffusion dipole in a homogeneous half-space, with a
// matched boundary. Distances in mm, optical coefficients in mm⁻¹.
// https://pmc.ncbi.nlm.nih.gov/articles/PMC6757447/ (Appendix B, B-1)
export const minSeparation = 10;
export const maxSeparation = 40;
const background = .002;
const area = 4; // mm²
const toMu = Math.LN10 * 1e-7; // decadic cm⁻¹ M⁻¹ × µM to Napierian mm⁻¹

export function reflectance(rho, absorption, scattering) {
  const diffusion = 1 / (3 * (absorption + scattering));
  const attenuation = Math.sqrt(absorption / diffusion);
  const z = 1 / scattering;
  const boundary = 2 * diffusion;
  function flux(depth) {
    const r = Math.sqrt(rho * rho + depth * depth);
    return depth * (attenuation + 1 / r) * Math.exp(-attenuation * r) / (r * r);
  }
  return (flux(z) + flux(z + 2 * boundary)) / (4 * Math.PI);
}

// Invert the decreasing reflectance curve by interpolating a calibration
// table. Build once per wavelength and geometry, not per time sample.
function calibrate(channel, rho) {
  const scattering = (channel.nm / 800) ** -1.2;
  const current = mu => 1000 * channel.response * area * reflectance(rho, mu, scattering);
  const step = .00005;
  const table = Float64Array.from({ length: 1601 }, (_, i) => current(background + step * i));
  function absorption(value) {
    let lo = 0, hi = table.length - 1;
    while (hi - lo > 1) {
      const mid = (lo + hi) >> 1;
      if (table[mid] > value) lo = mid;
      else hi = mid;
    }
    const f = Math.max(0, Math.min(1, (table[lo] - value) / (table[lo] - table[hi])));
    return step * (lo + f) / toMu;
  }
  return {
    measure: (oxy, deoxy) => current(background + toMu * (channel.oxy * oxy + channel.deoxy * deoxy)),
    absorption,
    // Local differential pathlength, −∂ln(R)/∂µa, distinct from depth.
    pathLength(value) {
      const mu = background + toMu * absorption(value);
      const h = 1e-6;
      return Math.log(current(mu - h) / current(mu + h)) / (2 * h);
    },
  };
}

export function diffuseProbe(channels, separation) {
  if (!Number.isFinite(separation) || separation < minSeparation || separation > maxSeparation) {
    throw new RangeError("Source–detector separation must be 10–40 mm");
  }
  const calibration = channels.map(channel => calibrate(channel, separation));
  return {
    separation,
    measure: (oxy, deoxy) => calibration.map(c => c.measure(oxy, deoxy)),
    absorption: (current, i) => calibration[i].absorption(current),
    pathLength: (current, i) => calibration[i].pathLength(current),
  };
}
