import { createMask } from "./presets.js";
import { reconstruct } from "./optics.js";

self.onmessage = ({ data: { size, preset, phase } }) => {
  const mask = phase ?? createMask(preset, size);
  const field = reconstruct(mask, size);
  const buffers = [field.power.buffer];
  if (!phase) buffers.push(mask.buffer);
  self.postMessage({ mask: phase ? undefined : mask, field }, buffers);
};
