/* Numerical model for continuous, left-to-right reflection raster acquisition.
   All internal signal charges are referred back to the primary photoelectron.
   Detector inputs are photon rates at room temperature under DC illumination. Browser and Node compatible. */
(function (host) {
  "use strict";

  const qElectron = 1.602176634e-19;
  const thermalNoise = 4 * 1.380649e-23 * 298.15;
  const poleMHz = (ohms, capacitancePf) => 1e6 / (2 * Math.PI * ohms * capacitancePf);

  // Replace the cascaded signal poles with a single pole at their combined −3 dB point.
  function combinedBandwidth(detectorMHz, amplifierMHz) {
    const a = detectorMHz ** 2, b = amplifierMHz ** 2;
    return Math.sqrt(2 * a * b / (a + b + Math.sqrt((a + b) ** 2 + 4 * a * b)));
  }

  function transimpedanceReadout(feedbackOhms, totalInputPf) {
    const bandwidthMHz = 300, voltageNoise = 2.5e-9;
    const feedbackPf = poleMHz(feedbackOhms, bandwidthMHz);
    return {
      part: "TI OPA858", topology: "Transimpedance amplifier", bandwidthMHz, feedbackOhms,
      totalInputPf, feedbackPf, ohms: feedbackOhms, swingV: 2,
      currentNoise: Math.hypot(Math.sqrt(thermalNoise / feedbackOhms), voltageNoise / feedbackOhms),
      capacitiveChargeNoise: voltageNoise * (totalInputPf + feedbackPf) * 1e-12
    };
  }

  function shuntReadout(loadOhms, voltageGain) {
    const gainResistor = 25, feedbackOhms = gainResistor * (voltageGain - 1);
    const parallelOhms = feedbackOhms / voltageGain;
    const voltageNoise = Math.hypot(0.98e-9, Math.sqrt(thermalNoise * parallelOhms),
      2.5e-12 * parallelOhms);
    return {
      part: "TI OPA855", topology: "Shunt and voltage amplifier", bandwidthMHz: 8000 / voltageGain,
      loadOhms, voltageGain, feedbackOhms, gainResistor, ohms: loadOhms * voltageGain, swingV: 2,
      currentNoise: Math.hypot(Math.sqrt(thermalNoise / loadOhms), voltageNoise / loadOhms, 2.5e-12)
    };
  }

  const pdReadout = transimpedanceReadout(2200, 4.2);
  const apdReadout = transimpedanceReadout(750, 12.2);
  const pmtReadout = shuntReadout(50, 20);
  const sipmReadout = shuntReadout(10, 10);
  const hpdReadout = {
    part: "TI OPA817", topology: "50 Ω termination and unity-gain buffer",
    bandwidthMHz: 800, voltageGain: 1, loadOhms: 50, swingV: 2,
    voltageNoise: 4.5e-9
  };
  function erf(x) {
    if (x === 0) return 0;
    const t = 1 / (1 + 0.3275911 * Math.abs(x));
    const p = (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t
      - 0.284496736) * t + 0.254829592) * t;
    return Math.sign(x) * (1 - p * Math.exp(-x * x));
  }

  // Fraction of a cell's area inside a centered uniform disk. Sample only edge cells.
  function diskCell(x, y, pitch, radius) {
    const half = pitch / 2;
    if (Math.hypot(Math.abs(x) + half, Math.abs(y) + half) <= radius) return 1;
    if (Math.hypot(Math.max(0, Math.abs(x) - half), Math.max(0, Math.abs(y) - half)) >= radius) return 0;
    const samples = 12;
    let inside = 0;
    for (let a = 0; a < samples; a++) {
      for (let b = 0; b < samples; b++) {
        const dx = x - half + (a + 0.5) * pitch / samples;
        const dy = y - half + (b + 0.5) * pitch / samples;
        if (dx * dx + dy * dy <= radius * radius) inside++;
      }
    }
    return inside / samples ** 2;
  }

  const sipm = {
    id: "sipm", short: "SiPM", name: "Hamamatsu S13360-3050CS",
    qe: 0.35, gain: 1.7e6, darkRate: 500e3, cells: 3600, pitchUm: 50,
    recoveryNs: 30, crossTalk: 0.03, capacitancePf: 320, tailNs: 30, tailCharge: 0.8,
    readout: sipmReadout,
    get detectorMHz() { return poleMHz(this.readout.loadOhms, this.capacitancePf); },
    get fastMHz() { return combinedBandwidth(this.detectorMHz, this.readout.bandwidthMHz); },
    get bandwidthMHz() {
      const fast = this.fastMHz, slow = 1000 / (2 * Math.PI * this.tailNs);
      const a = fast ** 2, b = slow ** 2;
      const zero = (1 - this.tailCharge) * fast + this.tailCharge * slow;
      const coefficient = a + b - 2 * zero ** 2;
      return Math.sqrt(2 * a * b / (coefficient + Math.hypot(coefficient, 2 * fast * slow)));
    },
    get excess() { return 1 + this.crossTalk; }
  };
  const defaultBeamUm = 2000;
  const recentSiPMBeams = new Map();
  function validateBeamDiameter(diameterUm) {
    if (!Number.isFinite(diameterUm) || diameterUm < 50 || diameterUm > 2000)
      throw new RangeError("Beam diameter must be between 50 and 2000 µm.");
  }

  function sipmBeam(diameterUm = defaultBeamUm, gaussian = false) {
    validateBeamDiameter(diameterUm);
    const recent = recentSiPMBeams.get(gaussian);
    if (recent?.diameterUm === diameterUm) return recent;
    const grid = Math.sqrt(sipm.cells), pitch = sipm.pitchUm;
    const radius = diameterUm / 2, half = pitch / 2;
    const centers = Array.from({length: grid}, (_, i) => (i + 0.5 - grid / 2) * pitch);
    const scale = Math.SQRT2 / radius;
    const gaussianAxis = gaussian
      ? centers.map(x => (erf((x + half) * scale) - erf((x - half) * scale)) / 2) : null;
    const samples = [];
    let total = 0, max = 0;
    for (let y = 0; y < grid; y++) {
      for (let x = 0; x < grid; x++) {
        const value = gaussian ? gaussianAxis[x] * gaussianAxis[y] : diskCell(centers[x], centers[y], pitch, radius);
        samples.push(value);
        total += value;
        max = Math.max(max, value);
      }
    }
    // Group cells of similar irradiance, including a separate group for dark cells.
    const groups = new Map();
    for (const value of samples) {
      const bin = value === 0 ? 21 : Math.min(20, Math.floor(-2 * Math.log2(value / max)));
      const group = groups.get(bin) ?? { cells: 0, weight: 0 };
      group.cells++;
      group.weight += value / total;
      groups.set(bin, group);
    }
    const result = { diameterUm, capture: gaussian ? Math.min(1, total) : 1, groups: [...groups.values()] };
    recentSiPMBeams.set(gaussian, result);
    return result;
  }

  const detectors = [
    {
      id: "pd", short: "PD", name: "Photodiode", qe: 0.77, gain: 1,
      detectorMHz: 230, activeDiameterUm: 1200, excess: 1, darkRate: 3.12e7, readout: pdReadout,
      get bandwidthMHz() { return combinedBandwidth(this.detectorMHz, this.readout.bandwidthMHz); }
    },
    {
      id: "apd", short: "APD", name: "Avalanche photodiode", qe: 0.84, gain: 250,
      detectorMHz: 280, activeDiameterUm: 2000, noiseIndex: 0.3, darkRate: 2e6, readout: apdReadout,
      get excess() { return this.gain ** this.noiseIndex; },
      get bandwidthMHz() { return combinedBandwidth(this.detectorMHz, this.readout.bandwidthMHz); }
    },
    {
      id: "pmt", short: "PMT", name: "Hamamatsu H16201-50", transitNs: 20, qe: 0.45,
      gain: 1e6, riseTimeNs: 1, excess: 1.35, darkRate: 4e-9 / (qElectron * 1e6),
      limitA: 100e-6, activeDiameterUm: 5000, readout: pmtReadout,
      get detectorMHz() { return 1000 * Math.log(9) / (2 * Math.PI * this.riseTimeNs); },
      get bandwidthMHz() { return combinedBandwidth(this.detectorMHz, this.readout.bandwidthMHz); }
    },
    { id: "pc-pmt", short: "PC-PMT", name: "Photon counting PMT", activeDiameterUm: 8000, qe: 0.45, gain: 1e6, bandwidthMHz: null, excess: 1, darkRate: 50, deadNs: 20 },
    { id: "spad", short: "SPAD", name: "Hamamatsu C16531-050GD", activeDiameterUm: 50, qe: 0.60, gain: null, bandwidthMHz: null, excess: 1, darkRate: 20, deadNs: 20 },
    sipm,
    {
      id: "hpd", short: "HPD", name: "Hamamatsu Hypereon Hy-GaAsP",
      qe: 0.49, detectorMHz: 30, activeDiameterUm: 5000, excess: 1.05, darkRate: 0, readout: hpdReadout,
      readNoiseVrms: 100e-6, ceilingV: 2, assumedPeakV: 0.8e-3,
      // Area of a single-pole voltage pulse from one primary photoelectron.
      get pulseAreaVs() { return this.assumedPeakV / (2 * Math.PI * this.detectorMHz * 1e6); },
      get bandwidthMHz() { return combinedBandwidth(this.detectorMHz, this.readout.bandwidthMHz); }
    }
  ];

  function randomStream(seed) {
    let state = seed >>> 0;
    function uniform() {
      state = (state + 0x6D2B79F5) | 0;
      let z = Math.imul(state ^ state >>> 15, state | 1);
      z ^= z + Math.imul(z ^ z >>> 7, z | 61);
      return (((z ^ z >>> 14) >>> 0) + 0.5) / 4294967296;
    }
    let spare = null;
    function normal() {
      if (spare !== null) { const z = spare; spare = null; return z; }
      const r = Math.sqrt(-2 * Math.log(uniform()));
      const angle = 2 * Math.PI * uniform();
      spare = r * Math.sin(angle);
      return r * Math.cos(angle);
    }
    function gamma(shape) {
      if (shape < 1) return gamma(shape + 1) * Math.pow(uniform(), 1 / shape);
      const d = shape - 1 / 3, c = 1 / Math.sqrt(9 * d);
      for (;;) {
        const z = normal(), a = 1 + c * z;
        if (a <= 0) continue;
        const v = a * a * a, u = uniform();
        if (u < 1 - 0.0331 * z ** 4 || Math.log(u) < 0.5 * z * z + d * (1 - v + Math.log(v))) return d * v;
      }
    }
    // Exact Poisson waiting product at small means; rounded normal above 64.
    function poisson(mean) {
      if (mean <= 0) return 0;
      if (mean > 64) return Math.max(0, Math.floor(mean + Math.sqrt(mean) * normal() + 0.5));
      if (mean > 12) {
        // Split using the time of the m-th arrival, then condition on that time.
        const m = Math.floor(mean * 0.8);
        const arrival = gamma(m);
        if (arrival <= mean) return m + poisson(mean - arrival);
        let hits = 0;
        for (let k = 1; k < m; k++) if (uniform() < mean / arrival) hits++;
        return hits;
      }
      const stop = Math.exp(-mean);
      let prod = uniform(), n = 0;
      while (prod > stop) { n++; prod *= uniform(); }
      return n;
    }
    return { uniform, normal, gamma, poisson };
  }

  // Exact nonparalyzable event clock. Poisson primary/dark arrivals while live.
  // The remainder of a dead interval crosses the pixel boundary, even after a
  // flux change. At high rate, skip blocks of waiting times by gamma summation.
  function countGate(rate, dt, dead, clock, rng) {
    let last = clock.remaining - dead;
    let count = 0;
    const finish = () => {
      clock.remaining = Math.max(0, last + dead - dt);
      return count;
    };
    if (rate <= 0 || last + dead >= dt) return finish();
    for (;;) {
      const expected = (dt - last - dead) * rate / (1 + rate * dead);
      if (expected < 24) {
        const event = last + dead - Math.log(rng.uniform()) / rate;
        if (event > dt) return finish();
        last = event;
        count++;
        if (last + dead >= dt) return finish();
        continue;
      }
      let n = Math.max(1, Math.floor(expected)), waits = rng.gamma(n) / rate;
      if (last + n * dead + waits <= dt) {
        last += n * dead + waits;
        count += n;
        continue;
      }
      // A block crossed the gate. Its conditioned exponential intervals fill
      // a simplex; split their sum with a beta variate to locate the last hit.
      while (n > 1) {
        const left = Math.floor(n / 2);
        const x = rng.gamma(left), y = rng.gamma(n - left);
        const leftWait = waits * x / (x + y);
        if (last + left * dead + leftWait <= dt) {
          last += left * dead + leftWait;
          count += left;
          waits -= leftWait;
          n -= left;
        } else {
          waits = leftWait;
          n = left;
        }
      }
      return finish();
    }
  }

  function analogGate(duration, tau, inputNoise) {
    const ratio = duration / tau, mix = -Math.expm1(-ratio);
    const u = mix / ratio, v = -Math.expm1(-2 * ratio) / (2 * ratio);
    return { duration, ratio, mix, a: 1 - mix, u, weightVar: Math.max(0, v - u * u),
      whiteStd: inputNoise * Math.sqrt(duration / 2) };
  }

  // Superpose local primary-event rates. Use the summed mean avalanche charge
  // to choose the effective geometric crosstalk probability of the combined stream.
  function spatialSiPM(det, groups, bg, dt, baseAvail) {
    const count = groups.length, recRate = 1e9 / det.recoveryNs;
    const state = new Float64Array(count).fill(baseAvail);
    const cache = new Map();
    return function step(signal) {
      let coeff = cache.get(signal);
      if (!coeff) {
        coeff = new Float64Array(4 * count);
        for (let z = 0; z < count; z++) {
          const { cells, weight } = groups[z];
          const rate = bg * cells / det.cells + signal * weight;
          const equilibrium = 1 / (1 + rate / (cells * (1 - det.crossTalk) * recRate));
          const k = dt * recRate / equilibrium, change = -Math.expm1(-k);
          coeff.set([rate, equilibrium, change, change / k], 4 * z);
        }
        cache.set(signal, coeff);
      }
      let detected = 0, avalanches = 0;
      for (let z = 0; z < count; z++) {
        const j = z * 4, delta = state[z] - coeff[j + 1];
        const avail = coeff[j + 1] + delta * coeff[j + 3];
        state[z] -= delta * coeff[j + 2];
        const primary = coeff[j] * avail;
        detected += primary;
        avalanches += primary / (1 - det.crossTalk * avail);
      }
      return { mu: detected * dt, localP: avalanches ? 1 - detected / avalanches : 0 };
    };
  }

  function analogRailRate(det) {
    const circuit = det.readout;
    return det.pulseAreaVs ? Math.min(det.ceilingV, circuit.swingV / circuit.voltageGain) / det.pulseAreaVs
      : Math.min(det.limitA ?? Infinity, circuit.swingV / circuit.ohms)
        * (1 - (det.crossTalk || 0)) / (qElectron * det.gain);
  }

  function analogFrame(det, target, dt, fullRate, bg, rng, recordExpected, delaySeconds = 0, beamGroups = null) {
    const n = target.length, image = new Float32Array(n);
    const tau = 1 / (2 * Math.PI * (det.fastMHz ?? det.bandwidthMHz) * 1e6);
    const circuit = det.readout;
    const noiseBandwidth = Math.min(det.detectorMHz, circuit.bandwidthMHz) * 1e6;
    const noiseTau = 1 / (2 * Math.PI * (circuit.totalInputPf ? circuit.bandwidthMHz * 1e6 : noiseBandwidth));
    // One-sided noise bandwidth of a first-order low-pass is (π/2) f3dB.
    const inputNoise = det.pulseAreaVs
      ? Math.hypot(det.readNoiseVrms / Math.sqrt(Math.PI * noiseBandwidth / 2), circuit.voltageNoise) / det.pulseAreaVs
      : circuit.currentNoise / (qElectron * det.gain);
    const capacitiveRms = (circuit.capacitiveChargeNoise || 0) / (qElectron * (det.gain || 1) * Math.sqrt(4 * noiseTau));
    // Offset the photon stream relative to ADC gates. A fractional delay splits
    // each gate between adjacent source pixels before noise and filtering.
    const offset = delaySeconds / dt;
    const whole = Math.floor(offset + 1e-12);
    const fraction = Math.max(0, offset - whole);
    const earlyGate = fraction > 1e-12 ? analogGate(dt * fraction, tau, 0) : null;
    const mainGate = analogGate(earlyGate ? dt * (1 - fraction) : dt, tau, 0);
    // Only the SiPM has a slow charge component and it has no transit offset.
    const tailTau = det.tailNs ? det.tailNs * 1e-9 : 0;
    const tail = tailTau ? analogGate(dt, tailTau, 0) : null;
    const tailWeight = det.tailCharge ?? 0;
    const combinedRatio = tail ? mainGate.ratio + tail.ratio : 0;
    const covariance = tail ? -Math.expm1(-combinedRatio) / combinedRatio - mainGate.u * tail.u : 0;
    const tailSlope = covariance ? covariance / mainGate.weightVar : 0;
    const tailResidual = tail ? Math.max(0, tail.weightVar - covariance * tailSlope) : 0;
    const noiseGate = duration => {
      const gate = analogGate(duration, noiseTau, inputNoise);
      return {
        ...gate, heldStd: gate.whiteStd * Math.sqrt(gate.weightVar),
        capacitiveStepRms: capacitiveRms * Math.sqrt(gate.mix * (1 + gate.a))
      };
    };
    const earlyNoise = earlyGate && noiseGate(earlyGate.duration);
    const mainNoise = noiseGate(mainGate.duration);
    const p = det.crossTalk || 0, gainScale = 1 - p;
    const rail = analogRailRate(det) * dt;
    const clip = x => Math.max(-rail, Math.min(rail, x));
    const recRate = det.cells ? 1e9 / det.recoveryNs : 0;
    const baseAvail = det.cells ? recRate / (recRate + bg / (det.cells * gainScale)) : 1;
    const spatialStep = beamGroups ? spatialSiPM(det, beamGroups, bg, dt, baseAvail) : null;
    const baseRate = bg * baseAvail * gainScale / (1 - p * baseAvail);
    const baseline = clip(baseRate * dt);
    let state = baseRate * tau, meanState = state;
    let tailState = baseRate * tailTau, meanTailState = tailState;
    let electronicState = inputNoise * Math.sqrt(noiseTau / 4) * rng.normal();
    let capacitiveState = capacitiveRms ? capacitiveRms * rng.normal() : 0;
    function integrateNoise(gate) {
      const whiteCharge = gate.whiteStd * rng.normal();
      const held = gate.u * whiteCharge + gate.heldStd * rng.normal();
      let read = gate.mix * electronicState + whiteCharge - held;
      electronicState = gate.a * electronicState + held;
      // Capacitive voltage noise is differentiated. Its charge integral is
      // the change in filtered capacitor charge between the two gate edges.
      if (capacitiveRms) {
        const next = gate.a * capacitiveState + gate.capacitiveStepRms * rng.normal();
        read += next - capacitiveState;
        capacitiveState = next;
      }
      return read;
    }
    let expectedCharge = 0;
    function integrate(sourceIndex, gate) {
      const { duration, ratio, mix, a, u, weightVar } = gate;
      const signal = sourceIndex >= 0 ? fullRate * target[sourceIndex] : 0;
      const incident = bg + signal;
      const zoned = spatialStep && spatialStep(signal);
      const localP = zoned ? zoned.localP : p;
      const mu = zoned ? zoned.mu : incident * duration;
      const chargePerEvent = gainScale / (1 - localP);
      const idealCharge = mu * chargePerEvent;
      // Individual pulses at low count. At high count, match conditional total
      // gain and retained-charge moments, preserving positivity and charge.
      const hits = rng.poisson(mu);
      let charge = 0, retained = 0, tailRetained = 0;
      if (hits <= 12) {
        for (let h = 0; h < hits; h++) {
          let pulse = 1;
          if (p) {
            while (rng.uniform() < localP) pulse++;
            pulse *= gainScale;
          } else if (det.excess > 1) {
            pulse = rng.gamma(1 / (det.excess - 1)) * (det.excess - 1);
          }
          charge += pulse;
          const age = rng.uniform();
          retained += pulse * Math.exp(-ratio * age);
          if (tail) tailRetained += pulse * Math.exp(-tail.ratio * age);
        }
      } else {
        const gainVar = p ? localP : det.excess - 1;
        charge = gainVar ? chargePerEvent * gainVar * rng.gamma(hits / gainVar) : hits;
        const weightScale = (1 + gainVar) / (hits + gainVar);
        const fractionVar = weightVar * weightScale;
        let retainedFraction = u;
        if (fractionVar > 1e-18 && u > 0 && u < 1) {
          const shape = u * (1 - u) / fractionVar - 1;
          const x = rng.gamma(u * shape), y = rng.gamma((1 - u) * shape);
          retainedFraction = x / (x + y);
        }
        retained = charge * retainedFraction;
        if (tail) {
          // Shared arrival times correlate fast and slow retained fractions.
          const estimate = tail.u + tailSlope * (retainedFraction - u)
            + Math.sqrt(tailResidual * weightScale) * rng.normal();
          tailRetained = charge * Math.max(retainedFraction, Math.min(retainedFraction ** (tau / tailTau), estimate));
        }
      }
      let read = mix * state + charge - retained;
      state = a * state + retained;
      if (recordExpected) {
        const meanRead = mix * meanState + idealCharge * (1 - u);
        meanState = a * meanState + idealCharge * u;
        expectedCharge += (1 - tailWeight) * meanRead;
        if (tail) {
          expectedCharge += tailWeight * (tail.mix * meanTailState + idealCharge * (1 - tail.u));
          meanTailState = tail.a * meanTailState + idealCharge * tail.u;
        }
      }
      if (tail) {
        const slowRead = tail.mix * tailState + charge - tailRetained;
        tailState = tail.a * tailState + tailRetained;
        read = (1 - tailWeight) * read + tailWeight * slowRead;
      }
      return read;
    }
    let sumExpected = 0, sumIdeal = 0, clippedPixels = 0;
    for (let i = 0; i < n; i++) {
      const sourceIndex = i - whole;
      expectedCharge = 0;
      const early = earlyGate ? integrate(sourceIndex - 1, earlyGate) + integrateNoise(earlyNoise) : 0;
      const read = early + integrate(sourceIndex, mainGate) + integrateNoise(mainNoise);
      if (Math.abs(read) >= rail) clippedPixels++;
      image[i] = (clip(read) - baseline) / (fullRate * dt);
      if (recordExpected) {
        sumExpected += clip(expectedCharge) - baseline;
        sumIdeal += fullRate * target[i] * dt;
      }
    }
    return { image, sumExpected, sumIdeal, clippedPixels };
  }

  function countingFrame(det, target, dt, fullRate, bg, rng, recordExpected) {
    const image = new Float32Array(target.length), dead = det.deadNs * 1e-9;
    const baselineRate = bg / (1 + bg * dead);
    const clock = { remaining: rng.uniform() < baselineRate * dead ? rng.uniform() * dead : 0 };
    let sumExpected = 0, sumIdeal = 0;
    for (let i = 0; i < target.length; i++) {
      const signalRate = fullRate * target[i], rate = signalRate + bg;
      const hits = countGate(rate, dt, dead, clock, rng);
      image[i] = (hits - baselineRate * dt) / (fullRate * dt);
      if (recordExpected) {
        sumExpected += (rate / (1 + rate * dead) - baselineRate) * dt;
        sumIdeal += signalRate * dt;
      }
    }
    return { image, sumExpected, sumIdeal };
  }

  function detectorAtGain(detector, options) {
    const gain = detector.id === "apd" ? options.apdGain : detector.id === "pmt" ? options.pmtGain : undefined;
    if (gain === undefined || gain === detector.gain) return detector;
    if (!Number.isFinite(gain) || gain < 1) throw new RangeError("Detector gain must be at least 1.");
    // Inherit the detector properties so the APD excess-noise getter uses the selected gain.
    return Object.create(detector, { gain: { value: gain, enumerable: true } });
  }

  function apertureCapture(detector, diameterUm, beam) {
    if (beam) return beam.capture;
    // Area overlap of centered circular disks under uniform irradiance.
    return Math.min(1, (detector.activeDiameterUm / diameterUm) ** 2);
  }

  function simulate(target, width, height, options = {}) {
    const { dwellUs = 0.05, photonRate = 2e7, backgroundRate = 2e5, seed = 13, beamUm = defaultBeamUm } = options;
    validateBeamDiameter(beamUm);
    if (!Number.isInteger(width) || !Number.isInteger(height) || width < 1 || height < 1 || target.length !== width * height)
      throw new RangeError("Target dimensions must match the reflectance array.");
    if (![dwellUs, photonRate, backgroundRate].every(Number.isFinite) || dwellUs <= 0 || photonRate <= 0 || backgroundRate < 0)
      throw new RangeError("Use positive dwell and photon rate, and nonnegative background.");
    let targetMean = 0, contrastSumSq = 0;
    for (let i = 0; i < target.length; i++) {
      const deviation = target[i] - targetMean;
      targetMean += deviation / (i + 1);
      contrastSumSq += deviation * (target[i] - targetMean);
      if (!(target[i] >= 0 && target[i] <= 1)) throw new RangeError("Reflectance must be between zero and one.");
    }
    return detectors.map((preset, j) => {
      const detector = detectorAtGain(preset, options);
      const dt = dwellUs * 1e-6;
      const beam = detector.cells ? sipmBeam(beamUm, Boolean(options.gaussianSiPM)) : null;
      const capture = apertureCapture(detector, beamUm, beam);
      const fullRate = photonRate * capture * detector.qe;
      const bg = backgroundRate * detector.qe + detector.darkRate;
      const run = detector.deadNs ? countingFrame : analogFrame;
      const streamSeed = (seed ^ Math.imul(j + 1, 0x9e3779b9)) >>> 0;
      // Shifting the ADC gate by the same fixed transit time cancels the relative delay.
      const delay = options.compensateTransit === false ? (detector.transitNs || 0) * 1e-9 : 0;
      const first = run(detector, target, dt, fullRate, bg, randomStream(streamSeed), true, delay, beam?.groups);
      const second = run(detector, target, dt, fullRate, bg, randomStream(streamSeed ^ 0x85ebca6b), false, delay, beam?.groups);
      let diff2 = 0, err2 = 0;
      for (let i = 0; i < target.length; i++) {
        diff2 += (first.image[i] - second.image[i]) ** 2;
        err2 += ((first.image[i] - target[i]) ** 2 + (second.image[i] - target[i]) ** 2) / 2;
      }
      const noise = Math.sqrt(diff2 / (2 * target.length));
      const meanEvents = first.sumExpected / target.length;
      const mean = meanEvents / (fullRate * dt);
      const snrDb = mean > 0 && noise > 0 ? 20 * Math.log10(mean / noise) : (mean > 0 ? Infinity : -Infinity);
      // A constant reconstruction at the target mean scores 0 dB.
      const fidelityDb = contrastSumSq > 0 ? 10 * Math.log10(contrastSumSq / err2) : null;
      const clippedPct = detector.deadNs ? null : 100 * first.clippedPixels / target.length;
      return { detector, capture, image: first.image, mean, noise, snrDb, fidelityDb, clippedPct, meanEvents, noiseEvents: noise * fullRate * dt,
        rmse: Math.sqrt(err2 / target.length),
        lossPct: first.sumIdeal ? Math.max(0, 100 * (1 - first.sumExpected / first.sumIdeal)) : 0 };
    });
  }
  // Flat-field calibration in primary events/s. For a SiPM zone the steady
  // rate, including its mean crosstalk gain, simplifies to r / (1 + r * t).
  function calibrateRange(preset, options) {
    const det = detectorAtGain(preset, options);
    const { beamUm = defaultBeamUm } = options;
    validateBeamDiameter(beamUm);
    const dt = 1 / options.speed;
    const bg = options.backgroundRate * det.qe + det.darkRate;
    const beam = det.cells ? sipmBeam(beamUm, Boolean(options.gaussianSiPM)) : null;
    const capture = apertureCapture(det, beamUm, beam);
    const groups = beam?.groups;
    const t = det.cells ? det.recoveryNs * 1e-9 / (1 - det.crossTalk) ** 2
      : (det.deadNs || 0) * 1e-9;
    const bgFactor = 1 + bg * t / (det.cells || 1);
    const baseline = bg / bgFactor;
    const rail = det.deadNs ? Infinity : analogRailRate(det);
    // Net mean divided by the ideal linear signal, after baseline subtraction.
    function retention(signal) {
      if (!groups) return 1 / (bgFactor * (bgFactor + signal * t));
      let fraction = 0;
      for (const { cells, weight } of groups) {
        fraction += weight / (bgFactor * (bgFactor + signal * weight * t / cells));
      }
      return fraction;
    }
    const empty = { floor: null, ceiling: null, db: null };
    if (baseline >= rail || 1 / bgFactor ** 2 <= 0.9) return empty;
    function usableMean(signal) {
      const retained = retention(signal);
      return retained >= 0.9 && baseline + signal * retained < rail;
    }
    let lo = 0, hi = 1;
    while (usableMean(hi)) hi *= 2;
    for (let i = 0; i < 44; i++) {
      const mid = (lo + hi) / 2;
      if (usableMean(mid)) lo = mid; else hi = mid;
    }
    const top = hi;
    const efficiency = capture * det.qe;
    const ceiling = top / efficiency;
    // Uniform illumination with stationary noise estimated across pixel gates.
    // Discard initial settling. Use a fixed stream for reproducible thresholds.
    const warmup = 128, gates = 4096;
    const flat = new Float32Array(warmup + gates).fill(1);
    function reachesFloor(signal) {
      const run = det.deadNs ? countingFrame : analogFrame;
      const sample = run(det, flat, dt, signal, bg, randomStream(0x7f4a7c15), false, 0, groups).image;
      let mean = 0, sumSq = 0;
      for (let i = warmup; i < sample.length; i++) {
        const delta = sample[i] - mean;
        mean += delta / (i - warmup + 1);
        sumSq += delta * (sample[i] - mean);
      }
      // The image is normalized by the ideal signal. The SNR threshold is
      // reached when the net flat-field mean equals one single-pixel deviation.
      return mean > 0 && sumSq > 0 && mean >= Math.sqrt(sumSq / (gates - 1));
    }
    if (!reachesFloor(top)) return { ...empty, ceiling };
    hi = top;
    while (reachesFloor(hi / 2)) hi /= 2;
    lo = hi / 2;
    for (let i = 0; i < 8; i++) {
      const mid = Math.sqrt(lo * hi);
      if (reachesFloor(mid)) hi = mid; else lo = mid;
    }
    return { floor: hi / efficiency, ceiling, db: 20 * Math.log10(top / hi) };
  }

  host.ScanModel = { detectors, simulate, calibrateRange, sipmBeam, defaultBeamUm };
})(globalThis);
(function (host) {
  "use strict";

  // Wang, Simoncelli and Bovik's five-scale weights. Scores use a common
  // linear reflectance display scale and valid Gaussian neighbourhoods.
  const scaleWeights = [0.0448, 0.2856, 0.3001, 0.2363, 0.1333];
  const luminanceStabiliser = 0.01 ** 2;
  const contrastStabiliser = 0.03 ** 2;

  function gaussianKernel(radius) {
    const weights = Array.from({length: radius + 1}, (_, i) => Math.exp(-i * i / (2 * 1.5 ** 2)));
    const total = weights[0] + 2 * weights.slice(1).reduce((sum, value) => sum + value, 0);
    return weights.map(value => value / total);
  }

  function gaussianValid(values, width, height, weights) {
    const radius = weights.length - 1;
    if (radius === 0) return values;
    const innerWidth = width - 2 * radius;
    const horizontal = new Float64Array(innerWidth * height);
    const blurred = new Float64Array(innerWidth * (height - 2 * radius));
    for (let y = 0; y < height; y++) {
      for (let x = 0; x < innerWidth; x++) {
        const i = y * width + x + radius;
        let value = values[i] * weights[0];
        for (let k = 1; k <= radius; k++) value += (values[i - k] + values[i + k]) * weights[k];
        horizontal[y * innerWidth + x] = value;
      }
    }
    for (let i = 0; i < blurred.length; i++) {
      const center = i + radius * innerWidth;
      let value = horizontal[center] * weights[0];
      for (let k = 1; k <= radius; k++) {
        const offset = k * innerWidth;
        value += (horizontal[center - offset] + horizontal[center + offset]) * weights[k];
      }
      blurred[i] = value;
    }
    return blurred;
  }

  function reduceScale(values, width, height) {
    const nextWidth = Math.floor(width / 2), nextHeight = Math.floor(height / 2);
    const smaller = new Float64Array(nextWidth * nextHeight);
    for (let y = 0; y < nextHeight; y++) {
      for (let x = 0; x < nextWidth; x++) {
        const i = 2 * (y * width + x);
        smaller[y * nextWidth + x] = (values[i] + values[i + 1] + values[i + width] + values[i + width + 1]) / 4;
      }
    }
    return smaller;
  }

  const displayReflectance = value => Math.max(0, Math.min(1, value));

  function createMsSsim(reference, width, height) {
    if (!Number.isInteger(width) || !Number.isInteger(height) || width < 1 || height < 1
      || reference.length !== width * height) throw new RangeError("Invalid reference dimensions.");

    const scales = [];
    let target = Float64Array.from(reference, displayReflectance);
    for (let level = 0; level < scaleWeights.length; level++) {
      const kernel = gaussianKernel(Math.min(5, Math.floor((Math.min(width, height) - 1) / 2)));
      const mean = gaussianValid(target, width, height, kernel);
      const variance = gaussianValid(target.map(value => value ** 2), width, height, kernel);
      for (let i = 0; i < variance.length; i++) variance[i] = Math.max(0, variance[i] - mean[i] ** 2);
      scales.push({ target, width, height, kernel, mean, variance });
      if (Math.min(width, height) < 2 || level === scaleWeights.length - 1) break;
      target = reduceScale(target, width, height);
      width = Math.floor(width / 2);
      height = Math.floor(height / 2);
    }
    const weightSum = scaleWeights.slice(0, scales.length).reduce((sum, value) => sum + value, 0);

    return function score(image) {
      if (image.length !== reference.length) throw new RangeError("Image dimensions must match the reference.");
      let values = Float64Array.from(image, displayReflectance);
      let quality = 1;
      for (const [level, scale] of scales.entries()) {
        const { target, width, height, kernel, mean, variance } = scale;
        const last = level === scales.length - 1;
        const imageMean = gaussianValid(values, width, height, kernel);
        const secondMoment = gaussianValid(values.map(value => value ** 2), width, height, kernel);
        const crossMoment = gaussianValid(values.map((value, i) => value * target[i]), width, height, kernel);
        let sum = 0;
        for (let i = 0; i < mean.length; i++) {
          const a = mean[i], b = imageMean[i];
          const imageVariance = Math.max(0, secondMoment[i] - b * b);
          const covariance = crossMoment[i] - a * b;
          const structure = (2 * covariance + contrastStabiliser) / (variance[i] + imageVariance + contrastStabiliser);
          const luminance = last ? (2 * a * b + luminanceStabiliser) / (a * a + b * b + luminanceStabiliser) : 1;
          sum += structure * luminance;
        }
        const factor = Math.max(0, Math.min(1, sum / mean.length));
        quality *= factor ** (scaleWeights[level] / weightSum);
        if (!last) values = reduceScale(values, width, height);
      }
      return quality;
    };
  }

  host.ImageQuality = { createMsSsim };
})(globalThis);
