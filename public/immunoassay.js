import { detectors, bins, binSeconds, measure, recordFlash, fraction } from "./assay-model.js";

const $ = id => document.getElementById(id);
const number = x => x.toLocaleString("en", {maximumSignificantDigits: 3});
const counts = x => x < .01 && x > 0 ? x.toExponential(1) : number(x);
const time = bin => (bin * binSeconds).toFixed(2);
const chart = $("chart");
const settings = $("settings");
let selected = detectors[1], options, readings, trace, curves = false;

function field(id, display) {
  const input = $(id);
  const value = input.valueAsNumber;
  const label = display(value);
  input.style.setProperty("--pct", 100 * (value - input.min) / (input.max - input.min) + "%");
  input.setAttribute("aria-valuetext", label);
  document.querySelector(`output[for="${id}"]`).value = label;
  return value;
}

const linear = x => x === 0 ? 0 : Number((10 ** x).toPrecision(3));
function readControls() {
  const first = field("first", n => time(n) + " s");
  $("duration").max = bins - first;
  const duration = field("duration", n => time(n) + " s");
  return {
    first, end: first + duration,
    diameter: Number($("spot").value),
    photons: linear(field("signal", x => number(linear(x)))),
    blank: linear(field("blank", x => number(linear(x)))),
    background: linear(field("background", x => number(linear(x)) + " ph/s"))
  };
}

function makeRows() {
  for (const detector of detectors) {
    const row = $("results").insertRow();
    row.style.setProperty("--key", detector.color);
    row.innerHTML = `<th scope="row"><button type="button"><i></i>${detector.id}<small>${detector.type}</small></button></th>
      <td data-name="Capture"></td><td data-name="Efficiency"></td><td data-name="Signal"></td>
      <td data-name="Optical blank"></td><td data-name="Dark"></td>
      <td data-name="SNR"><div class="score"><i></i><b></b></div></td>`;
    row.onclick = () => {
      selected = detector;
      update(true);
    };
  }
}

function update(repeat) {
  options = readControls();
  readings = detectors.map(detector => measure(detector, options));
  const best = readings.reduce((a, b) => a.snr > b.snr ? a : b);
  $("best").textContent = best.snr ? "Highest modelled SNR · " + best.detector.id : "No signal";
  readings.forEach(({detector, capture, net, optical, dark, snr}, i) => {
    const row = $("results").rows[i];
    row.querySelector("button").setAttribute("aria-pressed", detector === selected);
    const cells = [number(100 * capture) + "%", number(100 * detector.pde) + "%", counts(net), counts(optical), counts(dark)];
    cells.forEach((text, j) => row.cells[j+1].textContent = text);
    row.querySelector("b").textContent = counts(snr);
    row.querySelector(".score i").style.width = 100 * snr / (best.snr || 1) + "%";
  });

  if (repeat) trace = recordFlash(selected, options);
  const {first, end} = options;
  const reading = readings.find(r => r.detector === selected);
  const observed = trace.slice(first, end).reduce((sum, bin) => sum + bin.observed, 0);
  $("active").textContent = selected.type + " · " + selected.id;
  $("currentCurve").textContent = "Solid line · " + selected.id;
  $("currentCurve").style.color = selected.color;
  $("gate").textContent = time(first) + "–" + time(end) + " s · " + number(100 * fraction(first, end)) + "% of flash";
  $("observed").textContent = observed.toLocaleString("en");
  $("expected").textContent = counts(reading.net);
  $("snr").textContent = counts(reading.snr);
  $("photons").style.opacity = options.photons || options.blank ? 1 : 0;
  draw();
}

function draw() {
  if (!trace) return;
  const w = chart.clientWidth, h = chart.clientHeight;
  if (!w || !h) return;
  const dpr = Math.max(2, devicePixelRatio);
  chart.width = w * dpr;
  chart.height = h * dpr;
  const ctx = chart.getContext("2d");
  ctx.scale(dpr, dpr);
  const left = w < 450 ? 38 : 52, right = w - 16, top = 13, bottom = h - 24;
  const x = n => left + n * (right - left) / bins;
  const values = trace.flatMap(bin => [bin.expected, bin.observed]);
  const low = Math.min(0, ...values), high = Math.max(1, ...values);
  // Include even the smallest SNR for a late, narrow read window.
  const snrAt = (d, photons) => measure(d, {...options, photons}).snr;
  const min = curves ? Math.floor(Math.log10(Math.min(...detectors.map(d => snrAt(d, 1))))) : Math.floor(low);
  const max = curves ? Math.ceil(Math.log10(Math.max(...detectors.map(d => snrAt(d, 1e5))))) : Math.ceil(high);
  const y = value => bottom - (value - min) * (bottom - top) / (max - min);
  function line(points, color, weight, dash = []) {
    ctx.beginPath();
    points.forEach(([a,b], i) => i ? ctx.lineTo(a,b) : ctx.moveTo(a,b));
    ctx.setLineDash(dash);
    ctx.lineWidth = weight;
    ctx.strokeStyle = color;
    ctx.stroke();
  }
  const {first, end, photons} = options;
  ctx.font = "11px monospace";
  ctx.fillStyle = "#4f4564";
  ctx.textAlign = "right";
  if (!curves) {
    ctx.fillStyle = "#fffdf86b";
    ctx.fillRect(x(first), top, x(end) - x(first), bottom - top);
    ctx.fillStyle = "#4f4564";
  }
  const intervals = curves ? max - min : 5;
  for (let i = 0; i <= intervals; i++) {
    const v = min + (max - min) * i / intervals;
    line([[left,y(v)],[right,y(v)]], "#60597a38", 1);
    const label = curves ? "1e" + v : Number(v.toFixed(1)).toString();
    ctx.fillText(label, left - 5, y(v) + 4);
  }
  ctx.textAlign = "center";
  for (let i = 0; i <= 5; i++) {
    const u = x(i * 20);
    line([[u,top],[u,bottom]], "#60597a29", 1);
    ctx.fillText(curves ? ["1","10","100","1k","10k","100k"][i] : (i * .4).toFixed(1), u, bottom + 16);
  }
  if (curves) {
    if (photons) {
      const cursor = x(Math.log10(photons) * 20);
      line([[cursor,top],[cursor,bottom]], "#625273", 1, [3,3]);
    }
    for (const d of [...detectors.filter(d => d !== selected), selected]) {
      const path = Array.from({length: bins + 1}, (_, i) => {
        const snr = snrAt(d, 10 ** (i / 20));
        return [x(i), y(Math.log10(snr))];
      });
      line(path, d.color, d === selected ? 3 : 1.6, d === selected ? [] : [5, 3]);
      if (photons) {
        ctx.beginPath();
        ctx.arc(x(Math.log10(photons) * 20), y(Math.log10(snrAt(d, photons))), d === selected ? 5 : 3, 0, Math.PI * 2);
        ctx.fillStyle = d.color;
        ctx.fill();
      }
    }
  } else {
    line([[left,y(0)],[right,y(0)]], "#65577588", 1);
    for (const n of [first,end]) line([[x(n),top],[x(n),bottom]], "#76579e", 1, [4,3]);
    trace.forEach(({observed}, i) => {
      ctx.fillStyle = i >= first && i < end ? "#675493c9" : "#67549355";
      ctx.fillRect(x(i), y(0), (right-left) / bins * .8, y(observed) - y(0));
    });
    line(trace.map((bin, i) => [x(i+.5),y(bin.expected)]), "#a4462e", 2);
  }
}

function showCurves(enabled) {
  curves = enabled;
  $("pulse").setAttribute("aria-pressed", !enabled);
  $("sweep").setAttribute("aria-pressed", enabled);
  $("flash").hidden = $("gateInfo").hidden = enabled;
  $("curveHead").hidden = $("curveInfo").hidden = !enabled;
  chart.classList.toggle("curves", enabled);
  chart.setAttribute("aria-label", enabled ? "Expected SNR versus incident photons" : "Net count trace and integration window");
  draw();
}

for (const [i, height] of [26,69,96].entries()) {
  // Diagram only. Photon positions follow the three optical paths.
  const dot = document.createElementNS("http://www.w3.org/2000/svg", "circle");
  dot.setAttribute("r", "3.8");
  dot.style.offsetPath = `path('M52 72 L147 ${height} L222 69')`;
  dot.style.animationDelay = -i * .43 + "s";
  $("photons").append(dot);
}
document.querySelectorAll("a").forEach(link => {
  link.target = "_blank";
  link.rel = "noopener noreferrer";
});
$("pulse").onclick = () => showCurves(false);
$("sweep").onclick = () => showCurves(true);
settings.oninput = event => update(!["duration","first"].includes(event.target.id));
settings.onsubmit = event => {
  event.preventDefault();
  showCurves(false);
  update(true);
};
settings.onreset = () => {
  $("duration").max = bins;
  selected = detectors[1];
  showCurves(false);
  requestAnimationFrame(() => update(true));
};
makeRows();
update(true);
new ResizeObserver(draw).observe(chart);
