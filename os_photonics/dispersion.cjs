'use strict';

const modes = require('./modes.cjs');
const positive = v => Number.isFinite(v) && v > 0;

function material(spec) {
  if (spec?.model==="sellmeier") {
    const {analytic} = require("./materials.cjs");
    return lambda=>{
      if (Array.isArray(spec.valid_nm) && (lambda<spec.valid_nm[0] || lambda>spec.valid_nm[1]))
        return null;
      const {index,dn_per_nm} = analytic(spec,lambda);
      return {value:index[0],slope:dn_per_nm};
    };
  }
  if (positive(spec)) return () => ({value:spec, slope:0});
  const rows = spec?.samples;
  if (typeof spec?.source !== 'string' || !spec.source.trim() ||
      !Array.isArray(rows) || rows.length < 2 || !rows.every((row,i) =>
        Array.isArray(row) && (row.length === 2 || (row.length === 3 && row[2] === 0)) &&
        positive(row[0]) && positive(row[1]) && (!i || row[0] > rows[i-1][0]))) {
    throw new RangeError('need positive real index or sourced increasing [nm,n,0] table');
  }
  const slope = j => (rows[j][1] - rows[j-1][1]) / (rows[j][0] - rows[j-1][0]);
  return lambda => {
    if (lambda < rows[0][0] || lambda > rows.at(-1)[0]) return null;
    const j = rows.findIndex(row => row[0] >= lambda);
    const [x,n] = rows[j];
    if (lambda === x) {
      const left = j > 0 ? slope(j) : null;
      const right = j+1 < rows.length ? slope(j+1) : null;
      return {value:n, slope:left === right ? left : null, left, right};
    }
    return {value:n + (lambda-x)*slope(j), slope:slope(j)};
  };
}

// Differentiate the angle equation of modes.cjs within one material segment.
function group(point, te) {
  const {lambda, core, clad, V, mode} = point;
  const c = core.value, s = clad.value;
  const D = (c-s)*(c+s);
  const halfDPrime = c*core.slope - s*clad.slope;
  const VPrime = V * (halfDPrime/D - 1/lambda);
  const f = te ? 1 : (c/s)**2;
  const fPrime = te ? 0 : 2*f*(core.slope/c - clad.slope/s);
  const cos = mode.u/V, sin = mode.w/V;
  const denom = cos*cos + (f*sin)**2;
  const thetaPrime = (VPrime*cos - fPrime*sin*cos/denom)/(V*sin + f/denom);
  const derivative = (s*clad.slope + halfDPrime*sin*sin + D*sin*cos*thetaPrime)/mode.n_eff;
  return mode.n_eff - lambda*derivative;
}

module.exports = function dispersion(input) {
  const {wavelengths_nm, thickness_nm, n_core, n_clad, order=0, polarization, step_nm} = input;
  if (!Array.isArray(wavelengths_nm) || !wavelengths_nm.length || !wavelengths_nm.every(positive) ||
      !positive(thickness_nm) || !Number.isSafeInteger(order) || order < 0 ||
      !['TE','TM'].includes(polarization) || (step_nm !== undefined && !positive(step_nm))) {
    throw new RangeError('need positive wavelengths and thickness, TE or TM and nonnegative integer order');
  }
  const coreAt = material(n_core), cladAt = material(n_clad);
  function evaluate(lambda) {
    const core = coreAt(lambda), clad = cladAt(lambda);
    if (!positive(lambda) || !core || !clad) return {status:'outside_material_domain'};
    const base = {lambda, core, clad};
    if (core.value <= clad.value) return {...base, status:'no_index_guidance'};
    const {V,modes:solved,warnings} = modes({wavelength_nm:lambda, thickness_nm, polarization,
      n_core:core.value, n_clad:clad.value});
    const mode = solved.find(m => m.order === order);
    const gap = V - order*Math.PI/2;
    const status = mode ? 'guided' : gap <= 0 ? 'cutoff' : 'unresolved';
    return {...base, status, mode, V, gap, warnings};
  }

  const samples = wavelengths_nm.map(wavelength_nm => {
    const p = evaluate(wavelength_nm);
    const sample = {
      wavelength_nm, status:p.status, core:p.core ?? null, clad:p.clad ?? null,
      cutoff_margin:p.gap ?? null, warnings:p.warnings ?? [],
      n_eff:p.mode?.n_eff ?? null, beta_rad_m:p.mode?.beta_rad_m ?? null,
      n_group:null, derivative_status:'no_mode'
    };
    if (!p.mode) return sample;
    if (p.core.slope === null || p.clad.slope === null) {
      sample.derivative_status = 'table_edge_or_kink';
      return sample;
    }
    const ng = group(p, polarization === 'TE');
    if (!Number.isFinite(ng)) {
      sample.derivative_status = 'unresolved';
      return sample;
    }
    sample.n_group = ng;
    sample.derivative_status = 'implicit';
    sample.checks = [1,0.5].map(factor => {
      const h = factor*(step_nm ?? 1e-3*wavelength_nm);
      const lo = wavelength_nm - h, hi = wavelength_nm + h;
      if (!(lo < wavelength_nm && hi > wavelength_nm)) return {step_nm:h,status:'roundoff'};
      const a = evaluate(lo), b = evaluate(hi);
      if (!a.mode || !b.mode) {
        return {step_nm:h,status:'missing_neighbor',lower:a.status,upper:b.status};
      }
      const crosses = spec => spec.samples?.some(([x]) => lo < x && x < hi && x !== wavelength_nm);
      if (crosses(n_core) || crosses(n_clad)) {
        return {step_nm:h,status:'crosses_table_knot'};
      }
      const numeric = p.mode.n_eff - wavelength_nm*(b.mode.n_eff - a.mode.n_eff)/(hi-lo);
      return {step_nm:h,status:'checked',n_group:numeric,abs_delta:Math.abs(ng-numeric)};
    });
    return sample;
  });
  return {method:'implicit-slab-dispersion', polarization, order, thickness_nm,
    n_core, n_clad, samples};
};
