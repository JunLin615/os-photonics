'use strict';

const ports = require('./ports.cjs');
const pair = x => Array.isArray(x) && x.length === 2;
const realPair = x => pair(x) && x.every(Number.isFinite);
const positive = x => Number.isFinite(x) && x > 0;
const named = x => typeof x === 'string' && x.trim().length > 0;
const magnitude = z => Math.hypot(...z);
const map = (S,f) => S.map((row,i) => row.map((z,j) => f(z,i,j)));
const combine = (A,B,u,v) => map(A,(z,i,j) => z.map((x,k) => u*x+v*B[i][j][k]));
const phaseDiff = ([a,b],[c,d]) => Math.atan2(a*d-b*c,a*c+b*d);
const c_nm_fs = 299.792458;

function rotate(S,w,delays,sign) {
  return map(S,([a,b],i,j) => {
    const phase = sign*2*Math.PI*c_nm_fs*(delays[i]+delays[j])/w;
    if (!Number.isFinite(phase) || Math.abs(phase)*Number.EPSILON >= 1) {
      throw new RangeError('unresolved delay phase');
    }
    return [a*Math.cos(phase)-b*Math.sin(phase), a*Math.sin(phase)+b*Math.cos(phase)];
  });
}

function evaluate([a,b,c,d],t) {
  const mix = (x,y) => combine(x,y,1-t,t);
  const center = mix(b,c);
  return mix(mix(mix(a,b),center),mix(center,mix(c,d)));
}

module.exports = function network(input) {
  const {channels,reference_planes_nm,source,kind,samples,holdout=[],wavelengths_nm,
    reference_delays_fs:delays=[0,0],tolerance=1e-10,phase_floor=1e-12,
    phase_limit_rad=Math.PI/2} = input;
  if (!pair(channels) || !channels.every(named) || channels[0]===channels[1] ||
      !realPair(reference_planes_nm) || !realPair(delays) || !named(source) ||
      !['measured','synthetic','calculated','fitted'].includes(kind)) {
    throw new TypeError('need distinct channels, reference planes, delays, source and data kind');
  }
  if (!Array.isArray(samples) || samples.length < 2 || !Array.isArray(holdout) ||
      !Array.isArray(wavelengths_nm) || !wavelengths_nm.length || !wavelengths_nm.every(positive) ||
      !positive(phase_floor) || !positive(phase_limit_rad) || phase_limit_rad>Math.PI) {
    throw new RangeError('invalid samples, wavelengths or phase thresholds');
  }
  function check(S,wavelength_nm) {
    return ports({basis:channels.join('/'),wavelength_nm,sections:[{S,source}],tolerance}).components[0];
  }
  const seen = new Set();
  function validate(row) {
    const {wavelength_nm:w,S} = row;
    if (!positive(w) || seen.has(w)) throw new RangeError('need distinct positive fit and holdout wavelengths');
    for (const name of ['channels','reference_planes_nm','reference_delays_fs','kind','source']) {
      if (name in row && JSON.stringify(row[name]) !== JSON.stringify(name==='reference_delays_fs' ? delays : input[name])) {
        throw new RangeError('inconsistent sample metadata: '+name);
      }
    }
    seen.add(w);
    return {wavelength_nm:w,...check(S,w)};
  }
  const fit_checks = samples.map(validate);
  const held_checks = holdout.map(validate);
  const x = samples.map(row => row.wavelength_nm);
  if (x.some((v,j) => j && v<=x[j-1])) throw new RangeError('fit wavelengths must increase');
  const y = samples.map(({S,wavelength_nm:w}) => rotate(S,w,delays,-1));
  const h = x.slice(1).map((v,j) => v-x[j]);
  const secants = h.map((step,j) => combine(y[j+1],y[j],1/step,-1/step));
  // Quadratic-exact nonuniform interior slopes and one-sided end secants.
  const slopes = y.map((_,j) => {
    if (j===0) return secants[0];
    if (j===y.length-1) return secants.at(-1);
    const span = h[j-1]+h[j];
    return combine(secants[j-1],secants[j],h[j]/span,h[j-1]/span);
  });
  const curves = h.map((step,j) => [y[j],
    combine(y[j],slopes[j],1,step/3),
    combine(y[j+1],slopes[j+1],1,-step/3),y[j+1]]);
  const intervals = curves.map((curve,k) => {
    const principal_step_rad = map(curve[0],(a,i,j) => {
      const b = curve[3][i][j];
      return Math.min(magnitude(a),magnitude(b)) < phase_floor ? null : phaseDiff(a,b);
    });
    const phase_status = map(principal_step_rad,(v,i,j) => {
      if (v===null) return 'low_amplitude';
      if (Math.abs(v)>=phase_limit_rad) return 'large_step';
      return 'unchecked_turns';
    });
    // A Bezier segment is a convex combination of its controls.
    // Reapplying real per-port delays is unitary on each side.
    const gain_upper_bound = Math.max(...curve.map(S => check(S,x[k]).max_power_gain));
    const midpoint = (x[k]+x[k+1])/2;
    return {
      range_nm:[x[k],x[k+1]],principal_step_rad,phase_status,
      half_turn_delay_fs:x[k]*x[k+1]/(2*c_nm_fs*h[k]),
      gain_upper_bound,passivity_certified:gain_upper_bound<=1+tolerance,
      midpoint_check:check(evaluate(curve,0.5),midpoint)
    };
  });

  function predict(w) {
    const j = x.findIndex(v => v>=w);
    if (j<0 || w<x[0]) throw new RangeError('outside fit wavelength range');
    const exact = x[j]===w;
    const S = exact ? samples[j].S : rotate(evaluate(curves[j-1],(w-x[j-1])/h[j-1]),w,delays,1);
    return {wavelength_nm:w,S,interval:exact ? null : j-1,exact,...check(S,w)};
  }
  const predictions = wavelengths_nm.map(predict);
  const validation = holdout.map(({wavelength_nm:w,S},k) => {
    const prediction = predict(w);
    const errors = map(S,(z,i,j) => {
      const p = prediction.S[i][j];
      return {
        complex_error:Math.hypot(p[0]-z[0],p[1]-z[1]),
        power_delta:magnitude(p)**2-magnitude(z)**2,
        phase_delta_rad:Math.min(magnitude(p),magnitude(z))<phase_floor ? null : phaseDiff(z,p)
      };
    });
    const squared = errors.flat().reduce((sum,e) => sum+e.complex_error**2,0);
    return {wavelength_nm:w,observed:held_checks[k],prediction,errors,rms_complex:Math.sqrt(squared/4)};
  });
  return {
    method:'complex-hermite-delay-compensated',channels,reference_planes_nm,reference_delays_fs:delays,
    source,input_kind:kind,tolerance,phase_floor,phase_limit_rad,fit_checks,intervals,predictions,validation,
    heldout_rms_complex:validation.length
      ? Math.sqrt(validation.reduce((s,v) => s+v.rms_complex**2,0)/validation.length) : null
  };
};
