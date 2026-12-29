'use strict';

const channel = require('./channel.cjs');
const pair = v => Array.isArray(v) && v.length === 2 && v.every(Number.isFinite);
const power = ([a,b]) => a*a+b*b;

// Bilinear translation on the zero extension. Keep the entire translated
// support for a separate interpolation versus window-loss budget.
function translate(field,fx,fy,i,j) {
  let r = 0, q = 0;
  for (const dx of [0,1]) {
    for (const dy of [0,1]) {
      const value = field[j-dy]?.[i-dx];
      if (!value) continue;
      const w = (dx ? fx : 1-fx)*(dy ? fy : 1-fy);
      r += w*value[0];
      q += w*value[1];
    }
  }
  return [r,q];
}

function project(samples,mode,h) {
  // fields in samples already carry one factor of h from normalization.
  let r = 0, q = 0;
  const coarse = Array.from({length:4},() => [0,0]);
  for (const {i,j,value} of samples) {
    const weight = mode.field_m_inv[j][i]*h;
    const a = weight*value[0], b = weight*value[1];
    r += a;
    q += b;
    const group = coarse[2*(j%2)+i%2];
    group[0] += 4*a;
    group[1] += 4*b;
  }
  const amplitude = [r,q];
  const fraction = power(amplitude);
  return {
    order:mode.order,n_eff:mode.n_eff,edge_fraction:mode.edge_fraction,
    amplitude,fraction,
    decimation_delta:Math.max(...coarse.map(c => Math.abs(power(c)-fraction)))
  };
}

function scan(config,field,guide) {
  const {offset_nm=[0,0],direction_cosines=[0,0],aperture_radius_nm=null} = config;
  if (!pair(offset_nm) || !pair(direction_cosines) || power(direction_cosines) >= 1 ||
      (aperture_radius_nm !== null && !(Number.isFinite(aperture_radius_nm) && aperture_radius_nm > 0))) {
    throw new RangeError('expected xy offset, forward direction cosines and optional positive aperture radius');
  }
  const {nx,ny,spacing_nm:h,wavelength_nm,n_clad,modes} = guide;
  const [dx,dy] = offset_nm.map(v => v/h);
  const ix = Math.floor(dx), iy = Math.floor(dy);
  if (![ix,iy].every(Number.isSafeInteger)) throw new RangeError('offset exceeds grid precision');
  const [px,py] = direction_cosines.map(v => 2*Math.PI*n_clad*h*v/wavelength_nm);
  if (!(Math.max(Math.abs(px),Math.abs(py)) < Math.PI)) {
    throw new RangeError('tilt phase exceeds grid Nyquist limit');
  }

  const samples = [];
  let shifted = 0, window = 0, passed = 0, edge = 0;
  for (let y=0;y<=ny;y++) {
    for (let x=0;x<=nx;x++) {
      const [r,q] = translate(field,dx-ix,dy-iy,x,y);
      const p = r*r + q*q;
      shifted += p;
      const i = x+ix, j = y+iy;
      if (i<0 || j<0 || i>=nx || j>=ny) continue;
      window += p;
      const u = i-(nx-1)/2, v = j-(ny-1)/2;
      if (aperture_radius_nm !== null && h*Math.hypot(u,v) > aperture_radius_nm) continue;
      passed += p;
      if (i===0 || i===nx-1 || j===0 || j===ny-1) edge += p;
      const phi = px*u + py*v;
      const c = Math.cos(phi), s = Math.sin(phi);
      samples.push({i,j,value:[c*r-s*q,s*r+c*q]});
    }
  }
  const projected = modes.map(mode => project(samples,mode,h*1e-9));
  const coupled = projected.length ? projected.reduce((sum,m) => sum+m.fraction,0) : null;
  return {
    offset_nm,direction_cosines,aperture_radius_nm,tilt_step_rad:[px,py],
    interpolation_loss:1-shifted, window_loss:shifted-window, aperture_loss:window-passed,
    passed_fraction:passed, edge_fraction:edge, modes:projected,
    coupled_fraction:coupled, unprojected_fraction:coupled === null ? null : passed-coupled,
    conditional_fraction:passed > 0 && coupled !== null ? coupled/passed : null
  };
}

module.exports = function coupling(input) {
  const {field,cases=[{}]} = input;
  const guide = channel(input);
  const {nx,ny,spacing_nm,wavelength_nm,n_clad,diagnostics,iterations,
    max_transverse_phase_step_rad} = guide;
  if (!Array.isArray(field) || field.length !== ny || !field.every(row =>
      Array.isArray(row) && row.length === nx && row.every(pair)) ||
      !Array.isArray(cases) || !cases.length || !cases.every(c => c && typeof c === 'object' && !Array.isArray(c))) {
    throw new TypeError('expected complex field matching index_grid and nonempty alignment cases');
  }
  const norm = Math.sqrt(field.flat().reduce((sum,z) => sum+power(z),0));
  if (!(Number.isFinite(norm) && norm>0)) throw new RangeError('zero or unresolved input norm');
  const unit = field.map(row => row.map(z => z.map(a => a/norm)));
  return {
    method:'scalar-coherent-overlap', nx,ny,spacing_nm,wavelength_nm,n_clad,
    diagnostics,iterations,max_transverse_phase_step_rad,
    projected_orders:guide.modes.map(m => m.order),
    cases:cases.map(c => scan(c,unit,guide))
  };
};
