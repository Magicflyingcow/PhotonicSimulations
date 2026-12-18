import { TWO_PI } from "./optics.js";

// Matching lookup tables for the canvases, the phase swatch and their legends.
export const phaseStops = ["#252455", "#315e9a", "#39b9c1", "#b2ead4", "#ffda87", "#fa8057", "#bc3964", "#682864", "#252455"];
export const intensityStops = ["#050914", "#102552", "#3844a0", "#934bba", "#ed5376", "#ff9451", "#ffe18c", "#fffff5"];
export const greyStops = ["#000000", "#ffffff"];

function palette(stops) {
  const rgb = stops.map(stop => stop.slice(1).match(/../g).map(channel => parseInt(channel, 16)));
  return Array.from({ length: 256 }, (_, i) => {
    const p = (i / 255) * (rgb.length - 1);
    const j = Math.min(rgb.length - 2, Math.floor(p));
    return rgb[j].map((c, k) => Math.round(c + (rgb[j + 1][k] - c) * (p - j)));
  });
}
const phase = palette(phaseStops);
const intensity = palette(intensityStops);
const grey = palette(greyStops);

function write(pixels, i, colour) {
  pixels[i] = colour[0];
  pixels[i + 1] = colour[1];
  pixels[i + 2] = colour[2];
  pixels[i + 3] = 255;
}

export function drawMask(canvas, mask) {
  const ctx = canvas.getContext("2d");
  const image = ctx.createImageData(canvas.width, canvas.height);
  for (let i = 0; i < mask.length; i++) {
    write(image.data, 4 * i, phase[Math.round(255 * mask[i] / TWO_PI)]);
  }
  ctx.putImageData(image, 0, 0);
}

export function drawField(canvas, field, size, { zoom, gamma, log, mono }) {
  const ctx = canvas.getContext("2d");
  const width = size / zoom;
  const inset = (size - width) / 2;
  const image = ctx.createImageData(width, width);
  const colours = mono ? grey : intensity;
  const scale = Math.log1p(999);
  for (let y = 0; y < width; y++) {
    for (let x = 0; x < width; x++) {
      const relative = field.power[(y + inset) * size + x + inset] / field.peak;
      const level = log ? Math.log1p(999 * relative) / scale : relative;
      write(image.data, 4 * (y * width + x), colours[Math.round(255 * level ** gamma)]);
    }
  }
  ctx.putImageData(image, 0, 0);
}
