export const $ = id => document.getElementById(id);
export const reduced = matchMedia('(prefers-reduced-motion: reduce)').matches;

if (self === top) document.body.classList.add('standalone');

export function updateFields() {
  document.querySelectorAll('input[type=range]').forEach(input => {
    const { min, max, valueAsNumber: value, step, dataset } = input;
    input.style.setProperty('--level', 100 * (value - min) / (max - min) + '%');
    const digits = step.split('.')[1]?.length || 0;
    const label = value.toLocaleString('en-US', {minimumFractionDigits: digits, maximumFractionDigits: digits})
      + (dataset.unit ? ' ' + dataset.unit : '');
    input.previousElementSibling.textContent = label;
    input.setAttribute('aria-valuetext', label);
  });
}
updateFields();
document.addEventListener('input', updateFields, true);

const tabs = document.querySelectorAll('.tabs button');
tabs.forEach(button => button.onclick = () => {
  tabs.forEach(tab => {
    tab.setAttribute('aria-pressed', tab === button);
    $(tab.getAttribute('aria-controls')).hidden = tab !== button;
  });
});

export function playback(button, running, label, status) {
  document.querySelector('header').classList.toggle('active', running);
  button.textContent = running ? 'Pause' : label;
  $('status').textContent = running ? 'Running' : status;
}

// Keep the canvas backing size equal to the projection matrix. CSS scales the
// entire image into its frame, including non-square sinograms.
function palette(stops) {
  return Array.from({length: 256}, (_, i) => {
    const f = i / 255 * (stops.length - 1);
    const a = Math.min(Math.floor(f), stops.length - 2);
    return stops[a].map((v, j) => Math.round(v + (stops[a+1][j] - v) * (f - a)));
  });
}
export const warm = palette([[23,39,54],[68,73,99],[161,76,73],[230,125,66],[253,202,119],[255,253,221]]);
export const cool = palette([[23,39,54],[47,83,106],[72,133,148],[157,200,199],[255,253,235]]);

export function imageMap(canvas, data, width, height, colors = warm, peak = 0) {
  if (canvas.width !== width) canvas.width = width;
  if (canvas.height !== height) canvas.height = height;
  const ctx = canvas.getContext('2d');
  if (!peak) {
    for (const v of data) if (v > peak) peak = v;
  }
  const frame = ctx.createImageData(width, height);
  const scale = 255 / (peak || 1);
  for (let i = 0; i < data.length; i++) {
    const rgb = colors[Math.min(255, Math.max(0, Math.round(data[i] * scale)))];
    frame.data.set(rgb, i * 4);
    frame.data[i * 4 + 3] = 255;
  }
  ctx.putImageData(frame, 0, 0);
}

export const ink = '#314c63', clay = '#b44023', teal = '#146d70', paper = '#fffdf8';

export function line(ctx, x, y, u, v, color, weight = 1) {
  ctx.beginPath();
  ctx.moveTo(x, y);
  ctx.lineTo(u, v);
  ctx.strokeStyle = color;
  ctx.lineWidth = weight;
  ctx.stroke();
}

export function disk(ctx, x, y, r, fill, stroke, weight = 1) {
  ctx.beginPath();
  ctx.arc(x, y, r, 0, Math.PI * 2);
  if (fill) {
    ctx.fillStyle = fill;
    ctx.fill();
  }
  if (stroke) {
    ctx.strokeStyle = stroke;
    ctx.lineWidth = weight;
    ctx.stroke();
  }
}

// A 390-unit illustration with a fixed centre and extra space for labels on wide screens.
export function stage(canvas, paint) {
  const ctx = canvas.getContext('2d');
  function draw() {
    const scale = Math.min(canvas.width, canvas.height) / 390;
    ctx.resetTransform();
    ctx.clearRect(0, 0, canvas.width, canvas.height);
    ctx.translate(canvas.width / 2, canvas.height / 2);
    ctx.scale(scale, scale);
    ctx.save();
    disk(ctx, 0, 0, 160, '#f6f9fb80', '#8096ab');
    for (let i = 0; i < 120; i++) {
      line(ctx, 0, -166, 0, i % 5 ? -169 : -175, i % 5 ? '#869eb1' : ink);
      ctx.rotate(Math.PI / 60);
    }
    ctx.restore();
    paint(ctx, canvas.width / scale);
  }
  new ResizeObserver(() => {
    const dpr = Math.max(2, devicePixelRatio);
    canvas.width = Math.round(canvas.clientWidth * dpr);
    canvas.height = Math.round(canvas.clientHeight * dpr);
    draw();
  }).observe(canvas);
  return draw;
}
