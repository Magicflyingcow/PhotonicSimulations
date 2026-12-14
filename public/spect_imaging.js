import { $, imageMap, ink, disk, stage, updateFields } from './medical.js';
import { acquireScan, drawScanner } from './scanner.js';

const ui = {
  isotope: $('isotope'), mu: $('mu'), activity: $('activity'), diam: $('diam'),
  len: $('len'), intrinsic: $('intrinsic'), scatter: $('scatter'), views: $('views'),
  bins: $('bins'), timePerView: $('timePerView'), run: $('run'), step: $('step'), reset: $('reset'),
  animatePhotons: $('animatePhotons')
};

const isotopeDefaults = { tc99m:{mu:0.15}, i123:{mu:0.135}, tl201:{mu:0.19} };

const sources = [
  { x: -.28, y: -.12, sx: .11, sy: .11, weight: 1.2 },
  { x: .32, y: .25, sx: .08, sy: .08, weight: 1 },
  { x: .05, y: -.33, sx: .13, sy: .09, weight: .8 }
];

function drawSlice(ctx) {
  ctx.save();
  ctx.beginPath();
  ctx.ellipse(0, 0, 81, 70.2, 0, 0, Math.PI * 2);
  ctx.fillStyle = '#abc1d2';
  ctx.fill();
  ctx.strokeStyle = ink;
  ctx.lineWidth = 1.4;
  ctx.stroke();
  ctx.clip();
  ctx.beginPath();
  ctx.ellipse(9, 4.5, 16.2, 12.6, 0, 0, Math.PI * 2);
  ctx.fillStyle = '#6c889f';
  ctx.fill();
  for (const {x, y, sx, sy, weight} of sources) {
    ctx.save();
    ctx.translate(x * 90, y * 90);
    ctx.scale(sx * 90, sy * 90);
    ctx.globalAlpha = weight / 1.2;
    const glow = ctx.createRadialGradient(0, 0, 0, 0, 0, 2.7);
    glow.addColorStop(0, '#fff6d3');
    glow.addColorStop(.4, '#f3ab53');
    glow.addColorStop(1, '#e7843900');
    disk(ctx, 0, 0, 2.7, glow);
    ctx.restore();
  }
  ctx.restore();
}

const N = 96;
const phantom = new Float32Array(N*N), atten = new Float32Array(N*N);

function idx(x,y){ return y*N+x; }
function gauss(x,y,cx,cy,sx,sy,a){ const dx=(x-cx)/sx, dy=(y-cy)/sy; return a*Math.exp(-(dx*dx+dy*dy)/2); }
function createPhantom(){
  for(let y=0;y<N;y++) for(let x=0;x<N;x++){
    const nx=(x-(N/2))/ (N/2), ny=(y-(N/2))/(N/2);
    const body = (nx*nx/0.90**2 + ny*ny/0.78**2) <= 1 ? 1 : 0;
    let em = body*0.15;
    for (const {x, y, sx, sy, weight} of sources) {
      em += gauss(nx, ny, x, y, sx, sy, weight);
    }
    em -= gauss(nx,ny,0.1,0.05,0.18,0.14,0.45);
    phantom[idx(x,y)] = Math.max(0,em);
    atten[idx(x,y)] = body ? 1 : 0;
  }
}

function sampleBilinear(arr,x,y){
  if(x<0||x>=N-1||y<0||y>=N-1) return 0;
  const x0=x|0,y0=y|0,dx=x-x0,dy=y-y0;
  const a=arr[idx(x0,y0)], b=arr[idx(x0+1,y0)], c=arr[idx(x0,y0+1)], d=arr[idx(x0+1,y0+1)];
  return a*(1-dx)*(1-dy)+b*dx*(1-dy)+c*(1-dx)*dy+d*dx*dy;
}

function poisson(lambda){
  if(lambda<=0) return 0;
  if(lambda<35){ let L=Math.exp(-lambda),k=0,p=1; do{k++; p*=Math.random();}while(p>L); return k-1; }
  const n = lambda + Math.sqrt(lambda)*(Math.sqrt(-2*Math.log(Math.max(1e-9,Math.random())))*Math.cos(2*Math.PI*Math.random()));
  return Math.max(0,Math.round(n));
}

function projectAtAngle(theta, bins){
  const mu = Number(ui.mu.value), scatterFrac = Number(ui.scatter.value), activity = Number(ui.activity.value), tv = Number(ui.timePerView.value);
  const d = Number(ui.diam.value), L = Number(ui.len.value), intrinsic = Number(ui.intrinsic.value);
  const sensFactor = (d**4)/(L**2); // normalized tradeoff
  const countsScale = (activity*tv*1500) * (sensFactor/((1.8**4)/(28**2)));
  const depthMm = 110;
  const Rcoll = d*(L + depthMm)/L;
  const sigmaPix = (Math.sqrt(intrinsic*intrinsic + Rcoll*Rcoll) / 2.355) / 4.0; // ~4 mm/pixel scale

  const line = new Float32Array(bins);
  const c=Math.cos(theta), s=Math.sin(theta);
  for(let b=0;b<bins;b++){
    const t=((b+0.5)/bins - 0.5) * (N*1.2);
    let sum = 0, attLen = 0;
    for(let u=-N*0.8; u<=N*0.8; u+=0.8){
      const x = N/2 + t*c - u*s, y = N/2 + t*s + u*c;
      const em = sampleBilinear(phantom,x,y);
      const inBody = sampleBilinear(atten,x,y)>0.5;
      if(inBody) attLen += 0.08;
      const attenFactor = Math.exp(-mu * attLen);
      sum += em * attenFactor;
    }
    line[b] = Math.max(0,sum*countsScale*0.006);
  }

  // blur from resolution / collimator
  const rad = Math.max(1,Math.ceil(3*sigmaPix));
  const blurred = new Float32Array(bins);
  for(let i=0;i<bins;i++){
    let wsum=0,v=0;
    for(let k=-rad;k<=rad;k++){
      const j=i+k; if(j<0||j>=bins) continue;
      const w=Math.exp(-(k*k)/(2*sigmaPix*sigmaPix));
      v += line[j]*w; wsum+=w;
    }
    blurred[i]=v/Math.max(1e-9,wsum);
  }

  // scatter component as broad convolution
  const broad = new Float32Array(bins);
  for(let i=0;i<bins;i++){
    let v=0,wsum=0;
    for(let k=-12;k<=12;k++){
      const j=i+k; if(j<0||j>=bins) continue;
      const w=Math.exp(-(k*k)/(2*25));
      v += blurred[j]*w; wsum+=w;
    }
    broad[i]=v/wsum;
  }

  for(let i=0;i<bins;i++){
    const expected = (1-scatterFrac)*blurred[i] + scatterFrac*broad[i];
    line[i] = poisson(expected);
  }

  return line;
}

function ramLak(line){
  const n=line.length, out=new Float32Array(n);
  for(let i=1;i<n-1;i++) out[i]= -line[i-1] + 2*line[i] - line[i+1];
  out[0]=out[1]; out[n-1]=out[n-2];
  return out;
}

createPhantom();
imageMap($('truth'), phantom, N, N);
const view = {drawSlice, sources, angle: 0, progress: 0};
const paint = stage($('phantom'), (ctx, width) => drawScanner(ctx, width, view));

const scan = acquireScan({
  button: ui.run, size: N, center: N/2, span: N*1.2, sino: $('sino'),
  configure() {
    view.length = Number(ui.len.value);
    view.diameter = Number(ui.diam.value);
    view.channels = Number(ui.bins.value);
    const collimator = view.diameter * (view.length + 110) / view.length;
    const resolution = Math.hypot(collimator, Number(ui.intrinsic.value));
    const sensitivity = (view.diameter / 1.8) ** 4 * (28 / view.length) ** 2;
    $('resolution').textContent = resolution.toFixed(1) + ' mm';
    $('sensitivity').textContent = sensitivity.toFixed(2) + '×';
    return { views: Number(ui.views.value), bins: view.channels };
  },
  project: (angle, config) => projectAtAngle(angle, config.bins),
  filter: ramLak,
  display(sum, config, acquired, matrix) {
    imageMap($('recon'), sum, N, N);
    const counts = matrix.reduce((total, n) => total + n, 0);
    $('counts').textContent = counts.toLocaleString() + ' detected counts';
  },
  draw(angle, progress) {
    Object.assign(view, {angle, progress, photons: ui.animatePhotons.checked});
    paint();
  }
});

document.querySelector('.settings').oninput = ({target}) => {
  if (target === ui.animatePhotons) return scan.paint();
  if (target === ui.isotope) {
    ui.mu.value = isotopeDefaults[ui.isotope.value].mu;
    updateFields();
  }
  scan.reset();
};
ui.step.onclick = scan.step;
ui.reset.onclick = () => scan.reset();
