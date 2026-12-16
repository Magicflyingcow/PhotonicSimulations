// Use the same continuous ramp for the sensor and its intensity key.
const stops = ["#102a2e", "#20605b", "#50a187", "#e2bd60", "#ffdb7b", "#fff6ce"];
export const ramp = `linear-gradient(90deg, ${stops.join(",")})`;
const colours = stops.map(hex => hex.slice(1).match(/../g).map(c => parseInt(c, 16)));
const palette = Array.from({ length: 256 }, (_, index) => {
  const t = index / 255 * (colours.length - 1);
  const i = Math.min(colours.length - 2, Math.floor(t));
  return colours[i].map((channel, j) => channel + (colours[i + 1][j] - channel) * (t - i));
});

export function paintField(ctx, image, pixels) {
  for (let i = 0; i < pixels.length; i++) {
    const rgb = palette[Math.round(pixels[i] * 255)];
    image.data[i * 4] = rgb[0];
    image.data[i * 4 + 1] = rgb[1];
    image.data[i * 4 + 2] = rgb[2];
    image.data[i * 4 + 3] = 255;
  }
  ctx.putImageData(image, 0, 0);
}

// Draw both profiles along the same axis, rotated for the row sums.
export function paintProfile(ctx, sums, selected, vertical, bands) {
  const length = vertical ? ctx.canvas.height : ctx.canvas.width;
  const height = vertical ? ctx.canvas.width : ctx.canvas.height;
  const step = length / sums.length;
  const ink = vertical ? "#16675c" : "#a4462e";
  const min = bands ? Math.min(...sums) : 0;
  const span = Math.max(...sums) - min || 1;
  const baseline = height - 6;
  const at = i => step * (i + 0.5);
  const level = v => baseline - (v - min) / span * (height - 22);

  ctx.save();
  if (vertical) {
    ctx.translate(height, 0);
    ctx.rotate(Math.PI / 2);
  }
  ctx.clearRect(0, 0, length, height);
  if (bands) {
    sums.forEach((sum, i) => {
      ctx.fillStyle = `rgb(${palette[Math.round((sum - min) / span * 255)]})`;
      ctx.fillRect(i * step, 0, Math.ceil(step), height);
    });
  } else {
    ctx.strokeStyle = ink + "2a";
    ctx.lineWidth = 2;
    ctx.beginPath();
    for (let i = 1; i < 8; i++) {
      ctx.moveTo(i * length / 8, 0);
      ctx.lineTo(i * length / 8, height);
    }
    for (let i = 1; i < 4; i++) {
      ctx.moveTo(0, i * height / 4);
      ctx.lineTo(length, i * height / 4);
    }
    ctx.stroke();

    ctx.beginPath();
    sums.forEach((sum, i) => ctx.lineTo(at(i), level(sum)));
    ctx.lineJoin = "round";
    ctx.lineWidth = 6;
    ctx.strokeStyle = ink;
    ctx.stroke();
    ctx.lineTo(at(sums.length - 1), baseline);
    ctx.lineTo(at(0), baseline);
    const fill = ctx.createLinearGradient(0, 0, 0, height);
    fill.addColorStop(0, ink + "70");
    fill.addColorStop(1, ink + "12");
    ctx.fillStyle = fill;
    ctx.fill();

    ctx.beginPath();
    sums.forEach((sum, i) => {
      ctx.moveTo(at(i), baseline);
      ctx.lineTo(at(i), level(sum));
    });
    ctx.lineWidth = 2;
    ctx.strokeStyle = ink + "55";
    ctx.stroke();
  }

  ctx.beginPath();
  ctx.moveTo(at(selected), 0);
  ctx.lineTo(at(selected), height);
  ctx.lineWidth = 4;
  ctx.strokeStyle = bands ? "white" : ink;
  ctx.stroke();
  if (!bands) {
    ctx.beginPath();
    ctx.arc(at(selected), level(sums[selected]), 11, 0, Math.PI * 2);
    ctx.fillStyle = ink;
    ctx.fill();
    ctx.strokeStyle = "#fffdf8";
    ctx.stroke();
  }
  ctx.restore();
}
