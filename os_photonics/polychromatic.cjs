"use strict";

const psf = require("./psf.cjs");
const detector = require("./detector.cjs");
const otf = require("./otf.cjs");
const positive = x => Number.isFinite(x) && x>0;
const named = s => typeof s==="string" && s.trim();
const array = (n,f) => Array.from({length:n},(_,i)=>f(i));

function axis(a) {
  if (!Array.isArray(a) || a.length<2 || !a.every(Number.isFinite))
    throw Error("supply at least two finite focal positions per axis");
  const weights = a.map(()=>0);
  let maxStep = 0;
  for (let i=1; i<a.length; i++) {
    const d = a[i]-a[i-1];
    if (!positive(d)) throw Error("expected increasing physical coordinates");
    weights[i-1] += d/2;
    weights[i] += d/2;
    maxStep = Math.max(maxStep,d);
  }
  if (!positive(0.5/maxStep)) throw Error("unresolved axis step limit");
  return {weights,stepLimit:0.5/maxStep};
}

function aligned(a,b) {
  return a===undefined || (Array.isArray(a) && a.length===b.length && a.every((v,i)=>v===b[i]));
}

module.exports = function polychromatic({source,x_m,y_m,lines,frequencies_per_m,
                                          phase_floor,detector:geometry}) {
  if (!named(source) || !Array.isArray(lines) || !lines.length)
    throw Error("supply source and incoherent spectral lines");
  const X = axis(x_m), Y = axis(y_m);
  const nx = x_m.length, ny = y_m.length;
  const irradiance_W_m2 = array(ny,()=>array(nx,()=>0));
  let power_W = 0, summedWindow = 0, partial = false, undersampled = false, unknown = false;

  function metrics(data,watts,add) {
    if (!Array.isArray(data) || data.length!==ny) throw Error("invalid PSF height");
    let window_fraction=0, edge=0, peak=-1, ix=0, iy=0;
    for (let j=0; j<ny; j++) {
      if (!Array.isArray(data[j]) || data[j].length!==nx) throw Error("invalid PSF width");
      for (let i=0; i<nx; i++) {
        const v = data[j][i];
        if (!Number.isFinite(v) || v<0) throw Error("expected complete nonnegative PSF");
        if (add) irradiance_W_m2[j][i] += watts*v;
        const mass = X.weights[i]*Y.weights[j]*v;
        window_fraction += mass;
        if (!i || !j || i===nx-1 || j===ny-1) edge += mass;
        if (v>peak) { peak=v; ix=i; iy=j; }
      }
    }
    const window_W = watts*window_fraction;
    if (![window_fraction,window_W,watts*peak].every(Number.isFinite))
      throw Error("unresolved sampled power");
    return {window_fraction,window_W,remaining_W:watts-window_W,
      excess_integral:window_fraction>1+1e-12,
      edge_weight_fraction:window_fraction ? edge/window_fraction : null,
      peak_xy_m:peak ? [x_m[ix],y_m[iy]] : null, peak_W_m2:watts*peak,
      peak_on_edge:peak ? ix===0||ix===nx-1||iy===0||iy===ny-1 : null};
  }

  const components = lines.map(line=>{
    const {source,wavelength_nm,power_W:watts,pupil,psf_per_m2} = line;
    if (!named(source) || !positive(wavelength_nm) || !positive(watts) ||
        (pupil===undefined)===(psf_per_m2===undefined))
      throw Error("each line needs source, wavelength, positive power and either pupil or PSF");
    for (const data of pupil===undefined ? [line] : [line,pupil]) {
      if (!aligned(data.x_m,x_m) || !aligned(data.y_m,y_m) ||
          (data.frame!==undefined && data.frame!=="bench") ||
          (data.wavelength_nm!==undefined && data.wavelength_nm!==wavelength_nm))
        throw Error("inconsistent bench axes or wavelength");
    }
    const input = pupil===undefined ? line :
      psf({...pupil,frame:"bench",source,wavelength_nm,x_m,y_m});
    const result = metrics(input.psf_per_m2,watts,true);
    power_W += watts;
    summedWindow += result.window_W;
    partial ||= input.status==="partial_pupil";
    const flag = input.diagnostics?.focal_undersampling;
    undersampled ||= flag===true;
    unknown ||= typeof flag!=="boolean";
    return {source,wavelength_nm,power_W:watts,...result,
      status:input.status??"sampled",coverage:input.coverage??null,
      missing_indices:input.missing_indices??null,diagnostics:input.diagnostics??null};
  });
  if (!positive(power_W) || !Number.isFinite(summedWindow)) throw Error("invalid power sum");
  // Normalize once to the full incident line-power sum. Truncated windows
  // retain their missing mass before either detector integration or the OTF.
  const psf_per_m2 = irradiance_W_m2.map(row=>row.map(v=>v/power_W));
  const summary = metrics(psf_per_m2,power_W,false);
  const diagnostics = {step_limit_per_m:[X.stepLimit,Y.stepLimit],
    focal_undersampling:undersampled ? true : unknown ? null : false,
    any_excess_integral:components.some(c=>c.excess_integral),
    window_balance_error_W:summary.window_W-summedWindow};
  const image = {source,frame:"bench",status:partial?"partial_pupil":"sampled",
    x_m,y_m,psf_per_m2,diagnostics,...summary};
  const result = {source,power_W,lines:components,psf:image,irradiance_W_m2};
  if (frequencies_per_m!==undefined)
    result.otf = otf({source,psf:image,frequencies_per_m,phase_floor});
  if (geometry!==undefined)
    result.detector = detector({...geometry,source,psf:image,power_W});
  return result;
};
