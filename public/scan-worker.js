importScripts("./scan-model.js");

self.onmessage = ({ data: { target, width, height, options } }) => {
  const results = ScanModel.simulate(target, width, height, options);
  const score = ImageQuality.createMsSsim(target, width, height);
  for (const result of results) result.quality = score(result.image);
  self.postMessage(results, results.map(result => result.image.buffer));
};
