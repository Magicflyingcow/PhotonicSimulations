import { $, clay, cool, disk, imageMap, ink, line, paper, playback, reduced, teal } from './medical.js';
import { backproject } from './projection.js';

// Both scanners acquire parallel projections over half a revolution.
// Keep a single animation owner so changing acquisition settings or resetting
// cannot leave an old loop writing views into the new scan.
export function acquireScan({button, size, center, span, sino, configure, project, filter, display, draw}) {
  const sum = new Float32Array(size * size);
  let matrix, config, acquired, position, frame, lastTime;
  let running = false;

  function clear() {
    config = configure();
    matrix = new Float32Array(config.views * config.bins);
    sum.fill(0);
    position = acquired = 0;
  }

  function collect(until) {
    while (acquired < until) {
      const theta = acquired * Math.PI / config.views;
      const row = project(theta, config);
      matrix.set(row, acquired * config.bins);
      backproject(sum, size, center, span, filter(row), theta);
      acquired++;
    }
    imageMap(sino, matrix, config.bins, config.views, cool);
    $('viewsDone').textContent = acquired + ' / ' + config.views;
    display(sum, config, acquired, matrix);
  }

  function paint() {
    const angle = Math.max(0, position - 1) * Math.PI / config.views;
    $('readout').textContent = (angle * 180 / Math.PI).toFixed(1) + '°';
    draw(angle, position / config.views);
  }

  function run(next) {
    cancelAnimationFrame(frame);
    const finished = acquired === config.views;
    running = next && !finished;
    playback(button, running, finished ? 'Rescan' : acquired ? 'Resume' : 'Run', finished ? 'Complete' : acquired ? 'Paused' : 'Ready');
    if (running) {
      lastTime = performance.now();
      frame = requestAnimationFrame(tick);
    }
  }

  function tick(now) {
    const elapsed = Math.min(100, now - lastTime);
    lastTime = now;
    position = Math.min(config.views, position + elapsed * config.views / 12000);
    const target = Math.floor(position);
    if (target !== acquired) collect(target);
    paint();
    if (acquired === config.views) run(false);
    else frame = requestAnimationFrame(tick);
  }

  function reset(start = false, finish = false) {
    clear();
    position = finish ? config.views : 0;
    collect(position);
    paint();
    run(start);
  }

  button.onclick = () => {
    if (acquired === config.views) reset(true);
    else run(!running);
  };
  function step() {
    if (acquired === config.views) clear();
    position = acquired + 1;
    collect(position);
    paint();
    run(false);
  }

  reset(!reduced, reduced);
  return {reset, step, paint, refresh: () => display(sum, config, acquired, matrix)};
}

function detector(ctx, channels, y) {
  ctx.fillStyle = ink;
  ctx.fillRect(-111, y, 222, 20);
  ctx.fillStyle = paper;
  ctx.fillRect(-109, y + 2, 218, 16);
  const pitch = 216 / channels;
  ctx.fillStyle = teal;
  for (let i = 0; i < channels; i++) ctx.fillRect(-108 + pitch * i, y + 4, pitch * .77, 12);
}

export function drawScanner(ctx, width, {angle, progress, channels, drawSlice, sources, photons, length, diameter}) {
  ctx.save();
  ctx.setLineDash([4, 5]);
  line(ctx, -width / 2, 0, width / 2, 0, '#314c6355');
  line(ctx, 0, -190, 0, 190, '#314c6355');
  ctx.restore();
  disk(ctx, 0, 0, 155, '#faf9f2bd', ink, 1.5);
  disk(ctx, 0, 0, 149, null, '#92a9bc');
  disk(ctx, 0, 0, 104, '#e4ebee', '#96a9b6');
  if (width > 490) {
    ctx.fillStyle = ink;
    ctx.font = '12px monospace';
    ctx.fillText('90°', 186, 4);
    ctx.fillText('0°', 10, -179);
    ctx.fillText('180°', 10, 187);
  }
  ctx.beginPath();
  ctx.arc(0, 0, 160, -Math.PI/2, angle - Math.PI/2);
  ctx.strokeStyle = teal;
  ctx.lineWidth = 4;
  ctx.stroke();

  drawSlice(ctx);
  ctx.save();
  ctx.rotate(angle);
  disk(ctx, 0, -160, 5, teal, paper, 1.6);
  if (sources) {
    detector(ctx, channels, -142);
    const depth = length * .6;
    const slots = Math.round(95 / diameter);
    const pitch = 216 / slots;
    ctx.fillStyle = '#90a7ba';
    ctx.fillRect(-109, -122, 218, depth);
    for (let k = 0; k <= slots; k++) {
      const x = k * pitch - 108;
      line(ctx, x, -122, x, -122 + depth, ink, 1.3);
    }
    if (photons) {
      // Illustrative paths from the three emission peaks, in detector coordinates.
      const c = Math.cos(angle), s = Math.sin(angle);
      for (const source of sources) {
        const x = source.x * 90, y = source.y * 90;
        for (let i = -1; i <= 1; i++) {
          const slot = Math.floor((c * x + s * y + 108) / pitch) + i;
          const u = (slot + .5) * pitch - 108;
          const v = c * y - s * x;
          const t = (progress * 18 + (i+1) / 3 + x + 40) % 1;
          line(ctx, u, v, u, -122, '#ab432c68');
          line(ctx, u, v, u, v - (v + 122) * t, clay, 1.6);
          disk(ctx, u, v - (v + 122) * t, 3.5, clay, paper, 1.2);
        }
      }
    }
  } else {
    detector(ctx, channels, 114);
    ctx.fillStyle = ink;
    ctx.fillRect(-111, -132, 222, 17);
    ctx.fillStyle = '#f4c798';
    ctx.fillRect(-109, -130, 218, 13);
    ctx.fillStyle = clay;
    ctx.fillRect(-106, -124, 212, 5);
    const stride = Math.ceil(channels / 22);
    for (let i = 0; i < channels; i += stride) {
      const x = 216 * ((i + .5) / channels - .5);
      const y = -114 + 228 * ((progress * 12 + .5) % 1);
      line(ctx, x, -114, x, 114, '#b440237a', 1.1);
      line(ctx, x, Math.max(-114, y - 19), x, y, clay, 1.6);
      disk(ctx, x, y, 2.4, clay, paper, .7);
    }
  }
  ctx.restore();
}
