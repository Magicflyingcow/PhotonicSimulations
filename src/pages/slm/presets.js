import { fft2d, ifft2d, TWO_PI, mod2pi } from "./optics.js";

export function createMask(kind, SIZE) {
  const φ = new Float32Array(SIZE * SIZE);
  const idx = (x, y) => y * SIZE + x;

  function flipUD2D(input, N) {
    const out = new Float32Array(N * N);
    for (let y = 0; y < N; y++) {
      const yy = N - 1 - y;
      const src = y * N;
      const dst = yy * N;
      for (let x = 0; x < N; x++) out[dst + x] = input[src + x];
    }
    return out;
  }

  function ifftshift2D(input, N) {
    const out = new Float32Array(N * N);
    for (let y = 0; y < N; y++) {
      const ys = (y + (N >> 1)) & (N - 1);
      for (let x = 0; x < N; x++) {
        const xs = (x + (N >> 1)) & (N - 1);
        out[ys * N + xs] = input[y * N + x];
      }
    }
    return out;
  }

  function normalizeTargetToAmp(target) {
    const total = target.length;
    // Match the total power of the unnormalised FFT before mixing amplitudes.
    const power = target.reduce((sum, value) => sum + value, 0);
    const amp = new Float32Array(total);
    const s = power > 0 ? total / Math.sqrt(power) : 1;
    for (let i = 0; i < total; i++) amp[i] = Math.sqrt(target[i]) * s;
    // The target is drawn with DC at the center; FFT arrays expect DC at (0,0).
    // Map centered target → unshifted order and fix vertical axis.
    return ifftshift2D(flipUD2D(amp, SIZE), SIZE);
  }

  // Gerchberg–Saxton (phase-only) from target intensity
  function gsFromTarget(target, iters = 12, beta = 0.9) {
    const N = SIZE; const total = N * N;
    const ampT = normalizeTargetToAmp(target);
    const FR = new Float32Array(total); // Fourier plane (re)
    const FI = new Float32Array(total); // Fourier plane (im)
    for (let i = 0; i < total; i++) {
      const a = ampT[i];
      const ph = Math.random() * TWO_PI;
      FR[i] = a * Math.cos(ph);
      FI[i] = a * Math.sin(ph);
    }
    const tmpR = new Float32Array(N), tmpI = new Float32Array(N);
    const SR = new Float32Array(total), SI = new Float32Array(total); // SLM plane buffers

    for (let t = 0; t < iters; t++) {
      // To SLM plane
      SR.set(FR); SI.set(FI);
      ifft2d(SR, SI, N, tmpR, tmpI);
      // Enforce unit amplitude (phase-only SLM)
      for (let i = 0; i < total; i++) {
        const length = Math.sqrt(SR[i] ** 2 + SI[i] ** 2);
        SR[i] = length ? SR[i] / length : 1;
        SI[i] = length ? SI[i] / length : 0;
      }
      // Back to Fourier plane
      FR.set(SR); FI.set(SI);
      fft2d(FR, FI, N, tmpR, tmpI);
      // Enforce target amplitude with relaxation
      for (let i = 0; i < total; i++) {
        const curA = Math.sqrt(FR[i] ** 2 + FI[i] ** 2);
        const newA = beta * ampT[i] + (1 - beta) * curA;
        FR[i] = curA ? newA * FR[i] / curA : newA;
        FI[i] = curA ? newA * FI[i] / curA : 0;
      }
    }
    // Final SLM phase
    SR.set(FR); SI.set(FI);
    ifft2d(SR, SI, N, tmpR, tmpI);
    for (let i = 0; i < total; i++) φ[i] = mod2pi(Math.atan2(SI[i], SR[i]));
  }

  // Generate a simple smiley-face target intensity (eyes + arc mouth)
  function makeSmileyTarget(N) {
    const total = N * N;
    const T = new Float32Array(total);
    const cx = (N - 1) / 2, cy = (N - 1) / 2;

    const addDisk = (xc, yc, r, val = 1) => {
      const x0 = Math.max(0, Math.floor(xc - r));
      const x1 = Math.min(N - 1, Math.ceil(xc + r));
      const y0 = Math.max(0, Math.floor(yc - r));
      const y1 = Math.min(N - 1, Math.ceil(yc + r));
      const r2 = r * r;
      for (let y = y0; y <= y1; y++) {
        const dy = y - yc;
        for (let x = x0; x <= x1; x++) {
          const dx = x - xc;
          if (dx * dx + dy * dy <= r2) {
            const k = y * N + x;
            T[k] = Math.max(T[k], val);
          }
        }
      }
    };

    // Draw a thin circular ring by placing small disks along a circle
    const addRing = (xc, yc, r, w, val = 1) => {
      const samples = Math.max(256, Math.floor(2 * Math.PI * r));
      const rr = r;
      const rad = Math.max(1, w);
      for (let s = 0; s < samples; s++) {
        const th = (s / samples) * 2 * Math.PI;
        const x = xc + rr * Math.cos(th);
        const y = yc + rr * Math.sin(th);
        addDisk(x, y, rad, val);
      }
    };

    // Eyes (slightly larger for robustness)
    const eyeR = Math.round(N * 0.036);
    const eyeDx = N * 0.12;
    const eyeDy = N * -0.12; // moved eyes higher above center
    addDisk(cx - eyeDx, cy - eyeDy, eyeR, 1);
    addDisk(cx + eyeDx, cy - eyeDy, eyeR, 1);

    // Smile arc made of small disks
    const mouthR = N * 0.18;
    const mouthW = Math.round(N * 0.022); // thicker arc to reduce high‑freq noise
    const theta0 = (210 * Math.PI) / 180;
    const theta1 = (330 * Math.PI) / 180;
    const samples = 280;
    const cyM = cy + N * 0.06;
    for (let s = 0; s <= samples; s++) {
      const t = s / samples;
      const th = theta0 + (theta1 - theta0) * t;
      const x = cx + mouthR * Math.cos(th);
      const y = cyM + mouthR * Math.sin(th);
      addDisk(x, y, mouthW, 1);
    }

    // Head ring (face outline)
    const headR = N * 0.28;      // radius of the head
    const headW = Math.max(1, Math.round(N * 0.012)); // ring thickness via disk radius
    addRing(cx, cy, headR, headW, 1);

    return T;
  }

  function fillClear() {
    φ.fill(0);
  }

  function fillBlazed(fx = 8, fy = 0) {
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const u = x / SIZE, v = y / SIZE;
        const phase = TWO_PI * (fx * u + fy * v);
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillChecker() {
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const u = x / SIZE, v = y / SIZE;
        const phase = TWO_PI * (10 * u + 10 * v);
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillVortex(ell = 1) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const ang = Math.atan2(y - cy, x - cx);
        φ[idx(x, y)] = mod2pi(ell * ang + Math.PI);
      }
    }
  }

  function fillFresnelLens(strength = 8.0) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const scale = TWO_PI / (SIZE * SIZE) * strength * 8;
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const dx = x - cx, dy = y - cy;
        const phase = scale * (dx * dx + dy * dy);
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillCubicAiry(curvature = 22.0) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const normX = cx || 1;
    const normY = cy || 1;
    const strength = curvature / 6;
    for (let y = 0; y < SIZE; y++) {
      const yn = (y - cy) / normY;
      for (let x = 0; x < SIZE; x++) {
        const xn = (x - cx) / normX;
        const mixed = xn * yn * 0.35;
        const phase = strength * (xn * xn * xn + yn * yn * yn + mixed);
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillAxicon(strength = 12.0) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const scale = TWO_PI / Math.hypot(cx, cy) * (strength / 12);
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const r = Math.hypot(x - cx, y - cy);
        φ[idx(x, y)] = mod2pi(scale * r);
      }
    }
  }

  function fillHoneycombLattice(spacing = 18) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const norm = Math.max(cx, cy) || 1;
    const scale = spacing / norm;
    const kv = [
      [1, 0],
      [-0.5, Math.sqrt(3) / 2],
      [-0.5, -Math.sqrt(3) / 2],
    ];
    for (let y = 0; y < SIZE; y++) {
      const dy = y - cy;
      for (let x = 0; x < SIZE; x++) {
        const dx = x - cx;
        let re = 0, im = 0;
        for (const [kx, ky] of kv) {
          const angle = TWO_PI * scale * (kx * dx + ky * dy);
          re += Math.cos(angle);
          im += Math.sin(angle);
        }
        φ[idx(x, y)] = mod2pi(Math.atan2(im, re));
      }
    }
  }

  function fillSpiral(turns = 5, radialCycles = 14) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const maxR = Math.hypot(cx, cy);
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const dx = x - cx, dy = y - cy;
        const angle = Math.atan2(dy, dx);
        const rNorm = Math.hypot(dx, dy) / maxR;
        const phase = turns * angle + TWO_PI * radialCycles * rNorm;
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillLissajousWeave(freqX = 3, freqY = 5, cross = 4) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const normX = cx || 1;
    const normY = cy || 1;
    for (let y = 0; y < SIZE; y++) {
      const yn = (y - cy) / normY;
      for (let x = 0; x < SIZE; x++) {
        const xn = (x - cx) / normX;
        const weave = Math.sin(TWO_PI * freqX * xn) + Math.sin(TWO_PI * freqY * yn);
        const crossTerm = Math.sin(TWO_PI * cross * (xn + yn));
        const phase = weave + 0.8 * crossTerm;
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillForkedGrating(ell = 1, fx = 14, fy = 0) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    for (let y = 0; y < SIZE; y++) {
      const v = y / SIZE;
      for (let x = 0; x < SIZE; x++) {
        const u = x / SIZE;
        const angle = Math.atan2(y - cy, x - cx);
        const linear = TWO_PI * (fx * u + fy * v);
        const phase = linear + ell * angle + Math.PI; // π offset keeps fork centered
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillPetalLattice(petals = 8, radialFreq = 10) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const maxR = Math.hypot(cx, cy);
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const dx = x - cx, dy = y - cy;
        const angle = Math.atan2(dy, dx);
        const rNorm = Math.hypot(dx, dy) / maxR;
        const modulation = 2.5 * rNorm * Math.cos(petals * angle);
        const phase = petals * angle + TWO_PI * radialFreq * rNorm + modulation;
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillConcentricRings(rings = 24, chirp = 6) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const maxR = Math.hypot(cx, cy) || 1;
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const dx = x - cx, dy = y - cy;
        const rNorm = Math.hypot(dx, dy) / maxR;
        const radial = TWO_PI * rings * rNorm;
        const chirpTerm = TWO_PI * chirp * rNorm * rNorm;
        const phase = radial + chirpTerm;
        φ[idx(x, y)] = mod2pi(phase);
      }
    }
  }

  function fillGoldenSpiral(turns = 9, radialGain = 3.5) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const maxR = Math.hypot(cx, cy) || 1;
    const golden = (1 + Math.sqrt(5)) / 2;
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) {
        const dx = x - cx, dy = y - cy;
        const angle = Math.atan2(dy, dx);
        const rNorm = Math.hypot(dx, dy) / maxR;
        const logR = Math.log1p(rNorm * 4);
        const spiral = turns * angle + radialGain * golden * logR;
        const petalMod = 0.9 * rNorm * Math.sin(golden * angle * 2);
        φ[idx(x, y)] = mod2pi(spiral + petalMod);
      }
    }
  }

  function fillQuasicrystal(order = 8, freq = 16) {
    const cx = (SIZE - 1) / 2, cy = (SIZE - 1) / 2;
    const angles = Array.from({ length: order }, (_, n) => (TWO_PI * n) / order);
    for (let y = 0; y < SIZE; y++) {
      const v = (y - cy) / SIZE;
      for (let x = 0; x < SIZE; x++) {
        const u = (x - cx) / SIZE;
        let re = 0, im = 0;
        const radial = Math.hypot(u, v);
        for (const θ of angles) {
          const wx = Math.cos(θ);
          const wy = Math.sin(θ);
          const phase = TWO_PI * freq * (wx * u + wy * v) + radial * 12;
          re += Math.cos(phase);
          im += Math.sin(phase);
        }
        φ[idx(x, y)] = mod2pi(Math.atan2(im, re));
      }
    }
  }

  function fillRandom() {
    for (let k = 0; k < φ.length; k++) φ[k] = Math.random() * TWO_PI;
  }

  function fillMultispot(grid, spacing) {
    // A square array of plane waves separates into two 1D sums.
    // Limit the spacing to keep opposite orders distinct on smaller grids.
    const half = (grid - 1) / 2;
    const step = Math.min(spacing, Math.floor((SIZE - 1) / (2 * half)));
    // Quadratic phase offsets keep the plane waves from cancelling at
    // the same pixels when we discard the amplitude of their sum.
    const axis = new Float64Array(SIZE);
    for (let x = 0; x < SIZE; x++) {
      let re = 0, im = 0;
      for (let i = -half; i <= half; i++) {
        const angle = TWO_PI * i * step * x / SIZE + Math.PI * i * i / grid;
        re += Math.cos(angle);
        im += Math.sin(angle);
      }
      axis[x] = Math.atan2(im, re);
    }
    for (let y = 0; y < SIZE; y++) {
      for (let x = 0; x < SIZE; x++) φ[idx(x, y)] = mod2pi(axis[x] + axis[y]);
    }
  }

  switch (kind) {
    case "clear": fillClear(); break;
    case "blazed-x": fillBlazed(16, 0); break;
    case "blazed-y": fillBlazed(0, 16); break;
    case "checker": fillChecker(); break;
    case "vortex-l1": fillVortex(1); break;
    case "vortex-l2": fillVortex(2); break;
    case "fresnel": fillFresnelLens(8.0); break;
    case "airy-cubic": fillCubicAiry(28.0); break;
    case "axicon": fillAxicon(12.0); break;
    case "honeycomb": fillHoneycombLattice(20); break;
    case "spiral": fillSpiral(6, 16); break;
    case "rings": fillConcentricRings(26, 8); break;
    case "golden-spiral": fillGoldenSpiral(11, 4.2); break;
    case "quasicrystal": fillQuasicrystal(10, 18); break;
    case "weave": fillLissajousWeave(3, 5, 4); break;
    case "forked": fillForkedGrating(1, 18, 4); break;
    case "petal": fillPetalLattice(10, 9); break;
    case "random": fillRandom(); break;
    case "multispot": fillMultispot(5, 32); break;
    case "multispot7": fillMultispot(7, 24); break;
    case "smiley": gsFromTarget(makeSmileyTarget(SIZE), 28, 0.9); break;
    default: fillClear();
  }
  return φ;
}
