'use strict';

const fiber = require('./fiber.cjs');
const positive = x => Number.isFinite(x) && x>0;
const pair = v => Array.isArray(v) && v.length===2 && v.every(Number.isFinite);

function axis(v) {
  if (!Array.isArray(v) || v.length<2 || !v.every(Number.isFinite))
    throw new TypeError('need at least two finite points per axis');
  const weights = v.map(() => 0);
  let step = 0;
  for (let i=1; i<v.length; ++i) {
    const h = v[i]-v[i-1];
    if (!positive(h)) throw new RangeError('axes must strictly increase');
    weights[i-1] += h/2;
    weights[i] += h/2;
    step = Math.max(step,h);
  }
  return {weights,step};
}

module.exports = function fiberlaunch(input) {
  const {focal,phase_reference=focal.phase_reference,offset_m=[0,0],tilt_xy=[0,0],
    n=focal.n===undefined ? 1 : focal.n,focal_length_m:f=focal.focal_length_m,
    wavelength_nm=focal.wavelength_nm,n_core,n_clad,radius_nm} = input;
  const {frame,source,x_m:x,y_m:y,field_per_m:field} = focal;
  const X = axis(x), Y = axis(y);
  if (frame!=='bench' || typeof source!=='string' || !source.trim() ||
      !Array.isArray(field) || field.length!==y.length ||
      !field.every(row => Array.isArray(row) && row.length===x.length && row.every(pair)))
    throw new TypeError('need bench frame, source and complex field_per_m[y][x]');
  if (!pair(offset_m) || !pair(tilt_xy) || Math.hypot(...tilt_xy)>=1 || !positive(n) ||
      !['psf','plane'].includes(phase_reference) ||
      (phase_reference==='psf' ? !positive(f) : f!==undefined) ||
      (focal.n!==undefined && focal.n!==n) ||
      (focal.phase_reference!==undefined && focal.phase_reference!==phase_reference) ||
      (focal.focal_length_m!==undefined && focal.focal_length_m!==f) ||
      (focal.wavelength_nm!==undefined && focal.wavelength_nm!==wavelength_nm))
    throw new RangeError('inconsistent plane, wavelength, index, offset or tilt');
  const lambda = wavelength_nm*1e-9;
  if (!positive(lambda)) throw new RangeError('unresolved wavelength');
  const cycles = (a,t) => a*(t+(phase_reference==='psf' ? a/(2*f) : 0))*n/lambda;
  function phase(v,t) {
    const turns = v.map(a => cycles(a,t));
    let step = 0;
    for (let i=0; i<v.length; ++i) {
      if (!Number.isFinite(turns[i]) || Math.abs(turns[i])*Number.EPSILON>1e-6)
        throw new RangeError('unresolved phase ramp');
      if (i) {
        // Endpoint derivatives also catch quadratic phase with equal end values.
        const slope = a => Math.abs(t+(phase_reference==='psf' ? a/f : 0));
        step = Math.max(step,(v[i]-v[i-1])*n/lambda*Math.max(slope(v[i]),slope(v[i-1])));
      }
    }
    if (!Number.isFinite(step)) throw new RangeError('unresolved phase step');
    return {turns,step};
  }
  const px = phase(x,tilt_xy[0]), py = phase(y,tilt_xy[1]);
  const radii_nm = y.flatMap(b => x.map(a => Math.hypot(a-offset_m[0],b-offset_m[1])*1e9));
  // Only the normalized radial samples are used, independent of Gaussian waist.
  const mode = fiber({wavelength_nm,n_core,n_clad,radius_nm,waist_nm:radius_nm,radii_nm});
  const info = {method:'LP01-focal-projection',frame,source,wavelength_nm,n_core,n_clad,
    radius_nm,phase_reference,offset_m,tilt_xy,n,V:mode.V,
    pupil_status:focal.status ?? null,pupil_coverage:focal.coverage ?? null};
  if (mode.status!=='solved') return {...info,status:'unresolved',reason:mode.reason};

  // Every other point plus the last endpoint preserves the same rectangle.
  function coarseWeights(v) {
    const take = (_,i) => i%2===0 || i===v.length-1;
    const weights = axis(v.filter(take)).weights;
    let j=0;
    return v.map((a,i) => take(a,i) ? weights[j++] : 0);
  }
  const cx = coarseWeights(x), cy = coarseWeights(y);
  let P=0, M=0, re=0, im=0, cr=0, ci=0;
  for (let j=0; j<y.length; ++j) {
    for (let i=0; i<x.length; ++i) {
      const [a,b] = field[j][i];
      const m = mode.field_sqrtW_per_nm[j*x.length+i]*1e9;
      const dA = X.weights[i]*Y.weights[j];
      const angle = 2*Math.PI*(px.turns[i]%1+py.turns[j]%1);
      const c = Math.cos(angle), s = Math.sin(angle);
      P += dA*(a*a+b*b);
      M += dA*m*m;
      const real = m*(a*c-b*s), imag = m*(a*s+b*c);
      re += dA*real;
      im += dA*imag;
      cr += cx[i]*cy[j]*real;
      ci += cx[i]*cy[j]*imag;
    }
  }
  const amplitude = Math.hypot(re,im);
  const mesh_delta = x.length>2 || y.length>2 ? Math.hypot(re-cr,im-ci) : null;
  if (![P,M,amplitude**2,mesh_delta ?? 0].every(Number.isFinite)) throw new RangeError('unresolved field power');
  // Cauchy-Schwarz on the complement of the sampled rectangle.
  const bound = P<=1 && M<=1 ? Math.sqrt((1-P)*(1-M)) : null;
  const interval = bound===null ? null :
    [Math.max(0,amplitude-bound)**2, Math.min(1,amplitude+bound)**2];
  return {...info,status:'solved',n_eff:mode.n_eff,single_mode:mode.single_mode,
    field_window_fraction:P,mode_window_fraction:M,
    window_amplitude:[re,im],window_coupled_fraction:amplitude**2,
    unknown_amplitude_bound:bound,full_fraction_interval:interval,
    diagnostics:{coarsening_amplitude_delta:mesh_delta,
      mesh_delta_exceeds_tail:mesh_delta===null || bound===null ? null : mesh_delta>bound,
      window_power_excess:bound===null,
      step_over_radius:[X.step*1e9/radius_nm,Y.step*1e9/radius_nm],
      max_added_phase_step_cycles:[px.step,py.step],
      undersampling_warning:px.step>=0.5 || py.step>=0.5 ||
        focal.diagnostics?.focal_undersampling===true,
      mode_diagnostics:mode.diagnostics}};
};
