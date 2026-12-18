'use strict';
const $ = id => document.getElementById(id);
const width = 512, height = 352;
const pixelPitchUm = 0.5;
const wavelengthNm = 530;
const photonEnergyJ = 6.62607015e-34 * 299792458 / (wavelengthNm * 1e-9);
function returnPowerLabel(photonRate) {
  const watts = Number((photonRate * photonEnergyJ).toPrecision(3));
  if (watts >= 1e-3) return compact(watts / 1e-3) + ' mW';
  if (watts >= 1e-6) return compact(watts / 1e-6) + ' µW';
  if (watts >= 1e-9) return compact(watts / 1e-9) + ' nW';
  if (watts >= 1e-12) return compact(watts / 1e-12) + ' pW';
  if (watts >= 1e-15) return compact(watts / 1e-15) + ' fW';
  return compact(watts / 1e-18) + ' aW';
}
const targets = new Map();
const bgLevels = [0,1e4,2e4,5e4,1e5,2e5,5e5,1e6,2e6,5e6,1e7,2e7,4e7,7e7,1e8];
const apd = ScanModel.detectors.find(d => d.id === 'apd');
const pd = ScanModel.detectors.find(d => d.id === 'pd');
const analogPmt = ScanModel.detectors.find(d => d.id === 'pmt');
const countingPmt = ScanModel.detectors.find(d => d.id === 'pc-pmt');
const sipm = ScanModel.detectors.find(d => d.id === 'sipm');
const names = ['Photodiode','Avalanche photodiode',analogPmt.name + ' analog PMT','Photon-counting PMT',ScanModel.detectors.find(d => d.id === 'spad').name + ' SPAD',sipm.name + ' SiPM','Hamamatsu Hypereon Hy-GaAsP hybrid photodetector'];
const refs = [
 ['Hamamatsu S5971','https://www.hamamatsu.com/jp/en/product/optical-sensors/photodiodes/si-photodiodes/S5971.html'],
 ['Hamamatsu S12023 series datasheet','https://www.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/ssd/s12023-02_etc_kapd1007e.pdf'],
 ['Hamamatsu H16201-50 specifications','https://www.hamamatsu.com/us/en/product/optical-sensors/pmt/pmt-module/current-output-type/H16201-50.html'],
 ['Hamamatsu H10682-110','https://www.hamamatsu.com/eu/en/product/optical-sensors/pmt/pmt-module/photon-counting-head/H10682-110.html'],
 ['Hamamatsu C16531 series datasheet','https://www.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/ssd/c16531_series_kacc1312e.pdf'],
 ['Hamamatsu S13360-3050CS specifications','https://www.hamamatsu.com/us/en/product/optical-sensors/mppc/mppc_mppc-array/S13360-3050CS.html'],
 ['Hamamatsu Hypereon technology and typical performance','https://www.hamamatsu.com/us/en/product/optical-sensors/hypereon-technologies/Technologies.html']
];
let selected = 2, frame = null, acquired = null, serial = 0, busy = false;
const compact = n => Number(n.toPrecision(3)).toString();
const beamLabel = um => um >= 1000 ? compact(um / 1000) + ' mm' : um + ' µm';
const gainLabel = gain => gain.toLocaleString('en') + '×';
function unitRate(x,unit) {
  const [scale,prefix] = x >= 1e12 ? [1e12,'T'] : x >= 1e9 ? [1e9,'G'] : x >= 0.9995e6 ? [1e6,'M'] : x >= 1000 ? [1e3,'k'] : [1,''];
  return compact(x/scale)+' '+prefix+unit+'/s';
}
function params(){
  return {target:$('target').value, speed:Number((10**Number($('speed').value)).toPrecision(2)),
    photonRate:Number((10**Number($('flux').value)).toPrecision(2)),
    pmtGain:Number(compact(10**$('pmtGain').valueAsNumber)), apdGain:$('apdGain').valueAsNumber,
    beamUm:$('beamUm').valueAsNumber,
    gaussianSiPM:$('gaussianSiPM').checked, compensateTransit:$('compensateTransit').checked,
    backgroundRate:bgLevels[Number($('bg').value)], seed:$('seed').valueAsNumber};
}
function range(el){el.style.setProperty('--pct',100*(Number(el.value)-Number(el.min))/(Number(el.max)-Number(el.min))+'%')}
function updateOperatingMap(){
  const includeHpd = $('includeHpd').checked;
  const gaussian = $('gaussianSiPM').checked;
  const file = 'detector-operating-map' + (includeHpd ? '' : '-no-hpd') + (gaussian ? '-gaussian' : '') + '.png';
  const image = $('mapImage');
  const url = embeddedImageUrl(file);
  if (image.getAttribute('src') !== url) image.src = url;
  const candidates = includeHpd ? 'Seven detectors' : 'Six detectors excluding HPD';
  const geometry = 'Map uses a ' + beamLabel(ScanModel.defaultBeamUm) + ' return beam for all detectors.'
    + (gaussian ? ' The SiPM uses a Gaussian profile.' : '');
  image.alt = 'Best qualifying detector by scan speed and 530 nm return power for the Steps & line pairs target. ' + candidates + '. ' + geometry;
  $('mapLink').href = $('mapDownload').href = url;
  $('mapDownload').download = file;
  $('mapCandidates').textContent = candidates;
  $('mapGeometry').textContent = geometry + ' Map gains are fixed at 1,000,000× for the analog PMT and 250× for the APD.';
}
function controlsChanged(){
  const p=params();
  $('speedOut').textContent=unitRate(p.speed,'px');
  $('fluxOut').textContent=returnPowerLabel(p.photonRate);
  $('photonFluxOut').textContent=unitRate(p.photonRate,'ph');
  $('flux').setAttribute('aria-valuetext', $('fluxOut').textContent + ', ' + p.photonRate.toLocaleString('en') + ' photons per second');
  const diameter = beamLabel(p.beamUm);
  $('beamOut').textContent = diameter;
  $('beamUm').setAttribute('aria-valuetext', diameter);
  $('sipmCapture').hidden=!p.gaussianSiPM;
  if (p.gaussianSiPM) {
    const {capture} = ScanModel.sipmBeam(p.beamUm,true);
    const capturedRate = p.photonRate * capture;
    const missedRate = p.photonRate * (1 - capture);
    $('sipmGeometry').textContent = diameter + ' 1/e² diameter · ' + compact(100 * capture) + '% captured';
    $('sipmPower').textContent = returnPowerLabel(capturedRate);
    $('sipmFlux').textContent = unitRate(capturedRate,'ph');
    $('gaussianMissed').textContent = missedRate ? returnPowerLabel(missedRate) + ' · ' + unitRate(missedRate,'ph') : '0 W · 0 ph/s';
  }
  updateOperatingMap();
  $('bgOut').textContent=unitRate(p.backgroundRate,'ph');
  for (const id of ['pmtGain','apdGain']) {
    const label = gainLabel(p[id]);
    $(id+'Out').textContent = label;
    $(id).setAttribute('aria-valuetext', label);
  }
  for(const id of ['speed','flux','bg','pmtGain','apdGain','beamUm']) range($(id));
  const changed=acquired && JSON.stringify(p)!==JSON.stringify(acquired);
  $('status').textContent=busy?'Scanning…':changed?'Settings changed':frame?'Scan '+String(serial).padStart(3,'0')+' complete':'Preparing scan';
  $('run').querySelector('span').textContent = busy ? 'Scanning…' : changed ? 'Apply & run scan' : 'Run scan';
  $('status').classList.toggle('pending',!!changed||busy);
}
async function getTarget(id){
  if(targets.has(id)) return targets.get(id);
  const img=new Image(); img.src=embeddedImageUrl(id+'.png'); await img.decode();
  const c=document.createElement('canvas');c.width=width;c.height=height;
  const ctx=c.getContext('2d',{willReadFrequently:true});ctx.drawImage(img,0,0,width,height);
  const bytes=ctx.getImageData(0,0,width,height).data;
  const a=Float32Array.from({length:width*height},(_,i)=>bytes[i*4]/255);
  targets.set(id,a);return a;
}
// The reference and detector images share a palette. Each detector sets its own display limits.
const stops=[[0,[7,20,24]],[.12,[16,47,48]],[.32,[42,106,94]],[.56,[99,174,143]],[.78,[166,222,180]],[1,[223,249,213]]];
const palette=Array.from({length:256},(_,index)=>{
  const v=index/255, hi=stops.findIndex(p=>p[0]>=v);
  const [a,ca]=stops[Math.max(0,hi-1)],[b,cb]=stops[hi], t=b>a?(v-a)/(b-a):0;
  return ca.map((x,i)=>Math.round(x+(cb[i]-x)*t));
});
function frameRange(values){
  let min = Infinity, max = -Infinity;
  for (const value of values){
    if (value < min) min = value;
    if (value > max) max = value;
  }
  return {min, max};
}
function paint(canvas,values,{min,max} = {min:0,max:1}){
  canvas.width=width;canvas.height=height;
  const ctx=canvas.getContext('2d'), buf=ctx.createImageData(width,height);
  const span = max - min;
  for(let i=0;i<values.length;i++){
    const level = span > 0 ? (values[i] - min) / span : 0.5;
    const rgb=palette[Math.round(Math.min(1,Math.max(0,level))*255)],j=4*i;
    buf.data[j]=rgb[0];buf.data[j+1]=rgb[1];buf.data[j+2]=rgb[2];buf.data[j+3]=255;
  }
  ctx.putImageData(buf,0,0);
}
const snr=n=>Number.isFinite(n)?n.toFixed(1):n>0?'∞':'−∞';
function buildCards(){
  const cards=$('cards');
  ScanModel.detectors.forEach((d,i)=>{
    const btn=document.createElement('button');
    btn.type='button';btn.title=names[i];btn.setAttribute('aria-label','Inspect '+names[i]);
    btn.innerHTML='<span class="cardhead"><span>'+d.short+'</span><span class="radio"></span></span><canvas class="thumb" aria-hidden="true"></canvas><span class="cardmetric"><span>MS-SSIM</span><b></b></span>';
    btn.onclick=()=>{selected=i;inspect();$('output').animate([{opacity:.45},{opacity:1}],matchMedia('(prefers-reduced-motion: reduce)').matches?0:220)};cards.append(btn);
  });
}
function inspect(){
  if(!frame)return;
  const r=frame[selected],d=r.detector;
  [...$('cards').children].forEach((el,i)=>{
    el.setAttribute('aria-pressed',String(i===selected));
    el.querySelector('.radio').innerHTML=i===selected?'<svg><use href="#check"/></svg>':'';
  });
  $('activeName').textContent = names[selected];
  const {min,max} = r.displayRange;
  paint($('output'),r.image,r.displayRange);
  const flat = min === max;
  const digits = !flat && compact(min) === compact(max) ? 9 : 3;
  const limitLabel = value => String(Number(value.toPrecision(digits)));
  $('scaleLabel').textContent = flat ? 'Flat frame · reflectance' : 'Output min–max';
  $('scaleMin').textContent = limitLabel(min);
  $('scaleRamp').hidden = $('scaleMax').hidden = flat;
  $('scaleMax').textContent = limitLabel(max);
  const targetLabel = Array.from($('target').options).find(option => option.value === acquired.target).textContent;
  $('reference').setAttribute('aria-label', targetLabel + ' reference reflectance');
  $('output').setAttribute('aria-label', names[selected] + ' simulated image of ' + targetLabel);
  $('statQuality').textContent=r.quality.toFixed(3);
  $('activeShort').textContent=$('profileName').textContent=d.short;
  $('measName').textContent=['pmt','spad','sipm','hpd'].includes(d.id) ? d.name : d.short;
  const readings=[['Mean net signal',compact(r.mean*100)+' %'],['RMS temporal noise',compact(r.noise*100)+' %'],
    ['RMSE vs. target',compact(r.rmse*100)+' %'],['Mean response loss',compact(r.lossPct)+' %']];
  readings.push(['Calibrated fidelity',r.fidelityDb === null ? '—' : snr(r.fidelityDb)+' dB']);
  readings.push(['Temporal SNR', r.noise === 0 ? 'No measured variation' : snr(r.snrDb)+' dB']);
  if (r.clippedPct !== null) readings.push(['Pixels at output rail', compact(r.clippedPct)+' %']);
  if (d.readout) {
    readings.push(['Readout amplifier', d.readout.part]);
    if (d.id === 'apd') readings.push(['Detector bandwidth', compact(d.detectorMHz)+' MHz']);
    readings.push(['System bandwidth', compact(d.bandwidthMHz)+' MHz']);
  }
  if (d.id === 'pmt' || d.id === 'apd') readings.push(['Detector gain',gainLabel(d.gain)]);
  const capturedRate = acquired.photonRate * r.capture;
  readings.push(['Captured white return',returnPowerLabel(capturedRate)],
    ['Captured photon flux',unitRate(capturedRate,'ph')], ['Beam captured',compact(r.capture * 100)+'%']);
  if (d.transitNs) {
    const offsetPx = d.transitNs * 1e-9 * acquired.speed;
    readings.push(['Transit displacement', acquired.compensateTransit ? '0 px (corrected)' : compact(offsetPx)+' px']);
  }
  $('readings').innerHTML=readings.map(([k,v])=>'<div><dt>'+k+'</dt><dd>'+v+'</dd></div>').join('');
  plot();
}
function plot(){
  if(!frame)return;
  const canvas=$('plot'), row=+$('row').value;
  const targ=targets.get(acquired.target).subarray(row*width,(row+1)*width);
  const signal=frame[selected].image.subarray(row*width,(row+1)*width);
  range($('row'));$('rowLabel').textContent='Line '+(row+1)+' / '+height;
  const w=canvas.clientWidth,h=canvas.clientHeight,dpr=window.devicePixelRatio||1;
  if(w<20||h<20)return;
  canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr);
  const gc=canvas.getContext('2d');gc.scale(dpr,dpr);
  const l=41,rr=w-20,t=15,bt=h-21;
  const low=Math.min(0,Math.floor(Math.min(...signal)*4)/4);
  const high=Math.max(1,Math.ceil(Math.max(...signal)*4)/4);
  const X=x=>l+x*(rr-l)/(width-1),Y=y=>bt-(y-low)*(bt-t)/(high-low);
  gc.font='11px monospace';gc.fillStyle='#5b6c68';
  gc.textAlign='right';
  for(let i=0;i<=4;i++){
    const y=low+(high-low)*i/4,py=Y(y);
    gc.strokeStyle='#e2eae7';gc.beginPath();gc.moveTo(l,py);gc.lineTo(rr,py);gc.stroke();
    gc.fillText(Math.abs(y)>100?y.toExponential(0):String(Number(y.toFixed(2))),l-6,py+3);
  }
  gc.textAlign='center';
  for(const x of [0, width/4, width/2, 3*width/4, width-1]) gc.fillText(String(x*pixelPitchUm),X(x),bt+15);
  function trace(arr,color,dash,lw){gc.strokeStyle=color;gc.lineWidth=lw;gc.setLineDash(dash);gc.beginPath();
    for(let x=0;x<width;x++){if(x===0)gc.moveTo(X(x),Y(arr[x]));else gc.lineTo(X(x),Y(arr[x]))}gc.stroke();}
  trace(signal,'#0b8173',[],1.2);trace(targ,'#a4462e',[4,3],1.5);gc.setLineDash([]);
}
let rangeSerial = -1;
function renderDynamicRanges(){
  if (!$('rangePanel').open || !acquired || rangeSerial === serial) return;
  const white = acquired.photonRate;
  const limit = rate => returnPowerLabel(rate) + '<small>'+unitRate(rate,'ph')+'</small>';
  $('rangeResults').innerHTML = ScanModel.detectors.map(det => {
    const {floor, ceiling, db} = ScanModel.calibrateRange(det, acquired);
    const status = ceiling === null ? 'Background limited' : white > ceiling ? 'Above bright limit'
      : floor === null ? 'No overlap' : white < floor ? 'Below floor' : 'In range';
    const first = floor === null ? (ceiling === null ? '—' : 'Not reached') : limit(floor);
    return '<tr><th scope="row">'+det.short+'</th><td>'+first+'</td><td>'+(ceiling === null ? '—' : limit(ceiling))
      +'</td><td>'+(db === null ? 'No overlap' : db.toFixed(1)+' dB')+'</td><td>'+status+'</td></tr>';
  }).join('');
  $('rangeContext').textContent = 'Last scan · '+unitRate(acquired.speed,'px')+' · '+unitRate(acquired.backgroundRate,'ph')
    +' background · '+returnPowerLabel(white)+' white return · PMT '+gainLabel(acquired.pmtGain)+' · APD '+gainLabel(acquired.apdGain)
    +' · '+beamLabel(acquired.beamUm)+' beam'+(acquired.gaussianSiPM ? ' · Gaussian on SiPM' : '');
  rangeSerial = serial;
}
$('rangePanel').addEventListener('toggle', renderDynamicRanges);
// Keep the controls and progress animation available during both noisy frames.
function processRaster(target, options) {
  return new Promise((resolve, reject) => {
    const worker = new Worker('./scan-worker.js');
    worker.onmessage = ({data}) => {
      worker.terminate();
      resolve(data);
    };
    worker.onerror = error => {
      worker.terminate();
      reject(error);
    };
    worker.postMessage({target, width, height, options});
  });
}
async function runScan(event){
  if(event)event.preventDefault();if(busy||!$('controls').reportValidity())return;
  $('views').classList.add('scanning');
  busy=true;$('run').disabled=true;$('run').querySelector('span').textContent='Scanning…';controlsChanged();
  const p=params();
  try{
    const target=await getTarget(p.target);
    if (!frame) paint($('reference'),target);
    await new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
    const dt=1e6/p.speed;
    const next=await processRaster(target,{...p,dwellUs:dt});
    if(!next.every(r=>Number.isFinite(r.noise)&&Number.isFinite(r.rmse)))throw Error('Invalid measurement.');

    acquired=p;frame=next;serial++;
    paint($('reference'),target);
    next.forEach((r,i)=>{
      const card=$('cards').children[i];
      r.displayRange = frameRange(r.image);
      paint(card.querySelector('canvas'),r.image,r.displayRange);
      card.title = names[i] + (r.displayRange.min === r.displayRange.max ? ' · Flat frame' : ' · Frame min–max');
      card.setAttribute('aria-label', 'Inspect '+names[i]+', MS-SSIM '+r.quality.toFixed(3));
      card.querySelector('.cardmetric b').textContent=r.quality.toFixed(3);
    });
    const frameMs=width*height/p.speed*1e3;
    $('statDwell').innerHTML=compact(dt>=1?dt:dt*1e3)+' <small>'+(dt>=1?'µs':'ns')+'</small>';
    $('statFrame').innerHTML=compact(frameMs>=1000?frameMs/1000:frameMs)+' <small>'+(frameMs>=1000?'s':'ms')+'</small>';
    inspect();
    renderDynamicRanges();
  }catch(e){console.error(e);$('status').textContent='Scan failed. Try again.';return}
  finally{$('views').classList.remove('scanning');busy=false;$('run').disabled=false;$('run').querySelector('span').textContent='Run scan'}
  controlsChanged();
}
function setView(split){$('referencePane').hidden=!split;$('views').classList.toggle('single',!split);
  $('splitbtn').setAttribute('aria-pressed',String(split));$('outbtn').setAttribute('aria-pressed',String(!split));}
function writeNotes(){
  const rows=ScanModel.detectors.map((d,i)=>'<tr><td>'+names[i]+'</td><td>'+Math.round(d.qe*100)+'%</td><td>'+(d.pulseAreaVs ? 'Two-stage analog' : d.gain ? d.gain.toLocaleString() : 'Digital')+'</td><td>'+(d.bandwidthMHz?compact(d.bandwidthMHz)+' MHz':d.deadNs+' ns dead time')+'</td><td>'+(d.pulseAreaVs ? 'Included in dark baseline' : d.deadNs ? d.darkRate+' cps' : unitRate(d.darkRate,'e⁻'))+'</td></tr>').join('');
  const front=ScanModel.detectors.filter(d=>d.readout).map(d=>{
    const c=d.readout;
    const circuit=c.totalInputPf
      ? compact(c.feedbackOhms/1000)+' kΩ feedback · '+compact(c.feedbackPf)+' pF effective feedback · '+compact(c.totalInputPf)+' pF input'
      : c.loadOhms+' Ω load · '+c.voltageGain+'× voltage gain'+(c.gainResistor ? ' · '+c.feedbackOhms+' Ω / '+c.gainResistor+' Ω feedback' : '');
    const noise=d.pulseAreaVs
      ? compact(d.readNoiseVrms*1e6)+' µV RMS module + '+compact(c.voltageNoise*1e9)+' nV/√Hz buffer'
      : compact(c.currentNoise*1e12)+' pA/√Hz'+(c.totalInputPf ? ' + capacitive noise' : '');
    const ceiling=d.limitA ? compact(d.limitA*1e6)+' µA detector' : c.swingV+' V output';
    return '<tr><th scope="row">'+d.short+'</th><td>'+c.part+'<br><small>'+c.topology+'</small></td><td>'+circuit+'</td><td>'+compact(d.bandwidthMHz)+' MHz</td><td>'+noise+'</td><td>'+ceiling+'</td></tr>';
  }).join('');
  $('notesBody').innerHTML=
  '<h3>Optical scene &amp; raster</h3><p>A continuous-wave '+wavelengthNm+' nm laser samples a 256 × 176 µm field on a 0.5 µm grid (512 × 352 samples). The test patterns use bicubic interpolation of the original 1 µm samples, which include the 0.55 µm Gaussian spot (standard deviation). Each detector integrates signal and noise anew during every pixel dwell. Each row scans left to right with zero flyback time. Detector state carries across pixel and line boundaries.</p>'+
  '<p>For the SLO retinal target, the simulator uses grayscale image values as relative reflectance on its simulated raster and scale. The image was cropped, converted to grayscale and resized from Right eye retinal SLO image by James Cameron, Tom MacGillivray, Bal Dhillon and Siddharthan Chandran (University of Edinburgh, 2016). <a href="https://doi.org/10.7488/ds/1468" target="_blank" rel="noopener">Source image</a> · <a href="https://creativecommons.org/licenses/by/4.0/" target="_blank" rel="noopener">CC BY 4.0</a></p>'+
  '<p>The return power setting P gives the power in the whole beam at unit reflectance, before detector aperture losses. The shared diameter applies at the detector. A centered uniform disk is clipped by each detector’s active area. The circular active diameters are 1.2 mm for the PD, 2 mm for the APD, 5 mm for the analog PMT and HPD, 8 mm for the PC-PMT, and a nominal 50 µm for the SPAD. At a 2 mm beam diameter, the PD captures 36% and the SPAD captures 0.0625%. The captured flux sets signal shot noise and is used in the reflectance calibration. The background control specifies photons already incident on the active area. Dark arrivals are internal. The illumination spot on the target keeps its original size. The scene assumes spatially averaged speckle and constant optical alignment.</p>'+
  '<p>For the SiPM, the shared diameter sets a uniform spot or the 1/e² intensity diameter of a Gaussian. The 3 × 3 mm active area clips the Gaussian wings. The Gaussian option reports the power and photon flux that land on the SiPM. It integrates the profile over each 50 µm microcell and groups cells of similar irradiance. Each group tracks its own average recharge across scan pixels. Background and dark arrivals are uniform across the array.</p>'+
  '<h3>Representative detector settings</h3><p>The table lists the default gains. The analog PMT and APD sliders vary sensor multiplication. Gain changes the input-referred amplifier noise and optical headroom. The APD excess-noise factor follows the selected gain. The model holds primary dark-event rates, quantum efficiency and detector bandwidth fixed as gain varies. Analog bandwidth is the −3 dB cutoff of the complete readout. Digital channels use pulse-pair dead time.</p>'+
  '<div class="tablewrap"><table><thead><tr><th>Detector</th><th>Efficiency</th><th>Gain</th><th>Timing</th><th>Dark rate¹</th></tr></thead><tbody>'+rows+'</tbody></table></div><p><small>¹ Primary-equivalent dark events per second.</small></p>'+
  '<p>The ' + sipm.name + ' SiPM has 3,600 microcells at 50 µm pitch. At 25 °C and 3 V overvoltage, the <a href="https://hep.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/ssd/s13360_series_kapd1052e.pdf" target="_blank" rel="noopener">series datasheet</a> gives a typical gain of 1.7 × 10⁶, dark count of 500 kcps, and 3% prompt crosstalk. The <a href="https://hub.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/ssd/mppc_kapd9005e.pdf" target="_blank" rel="noopener">technical guide</a> measures a 30 ns microcell recovery time constant and shows a persistent pulse tail. The model uses the selected 35% PDE at 530 nm. The 320 pF terminal capacitance and 10 Ω shunt set the fast pulse component with the amplifier. The slow exponential has a ' + sipm.tailNs + ' ns decay constant and carries ' + (sipm.tailCharge * 100) + '% of the pulse charge in this representative readout model. Both components share the same avalanche arrivals. The tail can carry charge across several pixels. The slow charge fraction is a circuit assumption.</p>'+
  '<p>The H16201-50 analog PMT uses a user-selected ' + Math.round(analogPmt.qe * 100) + '% QE at 530 nm and a 100 µA model ceiling on dwell-averaged current. The datasheet lists a maximum output signal current of 40 µA. Its typical 4 nA anode dark current at +0.8 V control voltage corresponds to about 25,000 primary dark electrons/s at gain 10⁶. The 1.0 ns typical rise time gives an equivalent 350 MHz detector pole. The analog PMT uses a user-selected 20 ns fixed transit delay. With compensation enabled, the acquisition window shifts 20 ns later. With compensation disabled, features shift along the raster by 20 ns divided by the pixel dwell time. The transit model assumes a fixed delay.</p>'+
  '<p>The Hamamatsu C16531-050GD has a typical dark rate of 20 counts/s with its chip cooled to −20 °C. This simulation uses a user-selected 20 ns dead time, which gives a theoretical ceiling of 50 million counts/s. The datasheet lists a typical maximum count rate of 20 million counts/s for the physical module. The simulation uses a user-selected 60% photon detection efficiency at 530 nm. The datasheet specifies 65% typical at the 630 nm peak.</p>'+
  '<h3>Hypereon hybrid photodetector (HPD)</h3><p>The Hy-GaAsP photocathode converts about 49% of incident photons at 530 nm, estimated from the published typical PDE curve. Photoelectrons accelerate through 4 kV, producing charge in silicon that an avalanche diode multiplies. The <a href="https://www.hamamatsu.com/us/en/product/optical-sensors/hypereon-technologies/microscopy.html" target="_blank" rel="noopener">5 mm microscopy configuration</a> collects the full centered 2 mm beam.</p>'+
  '<p>The product specifications report about 100 µV RMS readout noise in darkness at 30 MHz and define the upper output level as 2 V into 50 Ω. The OPA817 buffers that terminated output at unity gain and adds its own voltage noise. The model integrates overlapping pulses and clips the dwell-averaged voltage at 2 V. The module’s dark baseline is modeled as filtered white noise.</p>'+
  '<p>For conversion between detected electrons and volts, this preset assumes a 0.8 mV single-electron pulse peak and an overall excess-noise factor of 1.05. The assumed exponential pulse has an area of 4.24 pV·s per photoelectron. These estimates set the input-referred noise and optical clipping point for the comparison. The manufacturer gives no calibrated single-electron pulse area or numerical excess-noise factor on the technology page.</p>'+
  '<h3>Analog readout circuits</h3><div class="tablewrap"><table><thead><tr><th>Detector</th><th>Amplifier</th><th>Circuit</th><th>System bandwidth</th><th>Readout noise</th><th>Limiting ceiling</th></tr></thead><tbody>'+front+'</tbody></table></div>'+
  '<p>The PD and APD use OPA858 transimpedance stages with an estimated 300 MHz cutoff and 0.4 pF of board stray capacitance. The total input capacitance includes 0.8 pF for the amplifier and 3 pF for the representative PD or 11 pF for the S8664-20K APD. The capacitance in the feedback column includes board and resistor parasitics. The PD uses a ' + compact(pd.detectorMHz) + ' MHz detector cutoff and gives about ' + compact(pd.bandwidthMHz) + ' MHz end to end. The APD uses the <a href="https://www.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/ssd/s8664_series_kapd1012e.pdf" target="_blank" rel="noopener">S8664-20K datasheet</a> cutoff of ' + compact(apd.detectorMHz) + ' MHz, specified at gain 50 and held fixed in this model. This gives about ' + compact(apd.bandwidthMHz) + ' MHz end to end. Each TIA adds resistor Johnson noise and input voltage noise, including the frequency-dependent current through the capacitance. The modeled receive swing is ±2 V relative to baseline.</p>'+
  '<p>The PMT and SiPM use OPA855 noninverting stages. The noise model includes the shunt and feedback resistors, amplifier voltage noise and an estimated input current noise density. The SiPM system bandwidth includes its slow tail. Other analog channels use one pole at the combined −3 dB point of the detector and readout. These are estimated circuit responses with ideal dwell integration, before ADC quantisation. PCB parasitics and stability need bench verification. <a href="https://www.ti.com/product/OPA858" target="_blank" rel="noopener">OPA858</a> · <a href="https://www.ti.com/product/OPA855" target="_blank" rel="noopener">OPA855</a> · <a href="https://www.ti.com/product/OPA817" target="_blank" rel="noopener">OPA817</a></p>'+
  '<h3>Noise, bandwidth &amp; saturation</h3><p>Analog channels draw shot noise from the detected signal, background and dark events. APD and PMT pulse gain fluctuates. The linear APD uses a user-selected ' + Math.round(apd.qe * 100) + '% QE at 530 nm. Its excess-noise factor is F = M<sup>0.3</sup>, about 5.24 at the default gain of 250. This scales the variance of multiplied signal, background and primary dark events by M²F. The amplifier current noise is referred back through the internal detector gain. The exponent is the S12023-series value at 800 nm, used here as an estimate at 530 nm and gain 250. Faster scans can leave charge from one pixel in the next, producing directional blur. Large Poisson means use a normal approximation.</p>'+
  '<p>The photon-counting PMT uses a user-selected ' + Math.round(countingPmt.qe * 100) + '% QE at 530 nm. The counting PMT and SPAD reject arrivals during a fixed dead interval after each accepted pulse. The rejected arrivals do not extend that interval. The SiPM models mean cell availability, recharge and prompt crosstalk. Afterpulsing, temperature drift and optical interference are outside this model.</p>'+
  '<h3>Image quality</h3><p>MS-SSIM compares the reconstructed scan with the reference at five spatial scales. It uses local contrast and structure at each scale and luminance at the coarsest scale. Both inputs use the same 0–1 reflectance scale with clipping at the endpoints. A perfect match scores 1. The image previews use a per-frame contrast stretch for inspection. The Steps &amp; line pairs target has five bands from top to bottom with periods of 32, 16, 8, 4 and 2 pixels along the scan, plus eight reflectance steps below. The operating map samples 31 speeds and 35 return powers. At each setting, the amplitude of the four-pixel modulation is measured on the mean raw scan from seeds 42–53 and compared with the reference amplitude. A detector must retain at least half that modulation and have a mean MS-SSIM above the flat-image score. <a href="https://www.cns.nyu.edu/pub/eero/wang03b.pdf" target="_blank" rel="noopener">MS-SSIM method</a></p>'+
  '<h3>Reading an acquisition</h3><p>The noise seed fixes independent random streams for each detector and repeat. Change it to acquire another realization. The simulator subtracts the expected dark and background baseline, then converts the net output back to reflectance using the low-flux gain. Each detector image and thumbnail maps its darkest and brightest measured pixel values to the two ends of the palette. A constant frame appears in a single midtone. The reference uses a fixed 0–1 scale. The line profile and measurements use the original calibrated reflectance values.</p>'+
  '<p><b>Mean net signal</b> is the predicted image-average output. Counting-channel predictions use the local steady-state dead-time response. <b>Temporal noise</b> is the RMS difference of two independent frames divided by √2. <b>Temporal SNR</b> is 20 log₁₀(mean net signal / temporal noise). A clipped signal can repeat with very little variation. <b>Calibrated fidelity</b> is 20 log₁₀(RMS target contrast / RMSE). Target contrast is the standard deviation of the reference reflectance. RMSE includes noise, blur and bias over both scans, before display color mapping. A uniform reconstruction at the target mean scores 0 dB. Uniform targets have no contrast and receive no fidelity score. <b>Pixels at output rail</b> is the fraction of displayed-frame pixels that hit either modeled analog output limit. Digital dead time and SiPM cell depletion can compress the response before any output rail is reached. <b>Response loss</b> compares predicted net signal with ideal linear output. Signal, noise and RMSE percentages are relative to unit reflectance.</p>'+
  '<h3>Usable single-pixel dynamic range</h3><p>The floor uses single-pixel SNR 1 on a uniform patch, following the absolute-sensitivity convention in <a href="https://www.emva.org/wp-content/uploads/EMVA1288Linear_4.0Release.pdf" target="_blank" rel="noopener">EMVA 1288</a>. The 10% compression criterion is a simulator choice. At each trial intensity, the calibration discards 128 settling pixels and uses the next 4096 pixels to estimate mean net signal and temporal standard deviation with a fixed noise seed. The bright limit uses the steady-state response, including dark and background loading, dead time, SiPM cell recovery and mean analog clipping. It uses the first of 10% loss relative to the background-free linear gain or the mean output reaching the rail. Values are model estimates and can lie outside the slider range. A bright limit of — means background alone has exhausted the linearity allowance or output headroom. Range in dB is 20 log₁₀(bright limit / floor). The white return is the chosen input at unit reflectance. The image scores also capture spatial blur and scene-dependent distortions.</p>'+
  '<h3>Manufacturer references</h3><ul>'+refs.map(([s,url],i)=>'<li>'+names[i]+' · <a href="'+url+'" target="_blank" rel="noopener">'+s+'</a></li>').join('')+'</ul>';
}
$('includeHpd').addEventListener('change',updateOperatingMap);
$('controls').addEventListener('input',controlsChanged);
$('controls').addEventListener('submit',runScan);
$('seed').addEventListener('invalid', () => { $('moreSettings').open = true; });
$('resetbtn').onclick=()=>{$('controls').reset();controlsChanged()};
$('splitbtn').onclick=()=>setView(true);$('outbtn').onclick=()=>setView(false);
function showModelNotes(){
  const dialog = $('dialog');
  const frame = window.frameElement;
  if (frame) {
    // Center the dialog in the visible portion of the auto-height simulation frame.
    const bounds = frame.getBoundingClientRect();
    const visibleTop = Math.max(0, -bounds.top);
    const visibleBottom = Math.min(bounds.height, window.parent.innerHeight - bounds.top);
    dialog.style.setProperty('--notes-center', ((visibleTop + visibleBottom) / 2) + 'px');
    dialog.style.setProperty('--notes-max-height', (.84 * (visibleBottom - visibleTop)) + 'px');
    dialog.classList.add('embedded-notes');
  }
  dialog.showModal();
}
$('notes').onclick = $('more').onclick = showModelNotes;
$('close').onclick = () => $('dialog').close();
$('dialog').onclick=e=>{if(e.target===$('dialog')){const r=$('dialog').getBoundingClientRect();if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)$('dialog').close()}};
$('rasterInfo').textContent = width + ' × ' + height + ' px';
$('row').max = height - 1;
$('row').value = Math.floor(height / 2);
$('row').oninput=plot;new ResizeObserver(plot).observe($('plot'));
$('wavelength').textContent = wavelengthNm + ' nm';
$('fluxMin').textContent = returnPowerLabel(10 ** Number($('flux').min));
$('fluxMax').textContent = returnPowerLabel(10 ** Number($('flux').max));
buildCards();writeNotes();controlsChanged();runScan();
