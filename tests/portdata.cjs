'use strict';

const portdata = require('../os_photonics/portdata.cjs');
const ports = require('../os_photonics/ports.cjs');
const multiport = require('../os_photonics/multiport.cjs');
const network = require('../os_photonics/network.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected reference-plane diagnostic');
}
const zero = [0,0], one = [1,0];
const base = {wavelength_nm:1000,channels:['L0','R0'],source:'synthetic',propagation_source:'synthetic',
  reference_planes_nm:[0,1000],target_planes_nm:[-250,1300],outward_sign:[-1,1],
  beta_rad_m:[2e6*Math.PI,4e6*Math.PI],alpha_power_m_inv:[1e6,2e6],
  S:[[[0.6,0],[0,0.8]],[[0,0.8],[0.6,0]]]};
const moved = portdata(base);
check(moved.before.unitary && !moved.after.unitary && moved.after.passive && moved.after.reciprocal);
near(moved.S[0][0][0],-0.6*Math.exp(-0.25));

// Compare an independent scattering cascade through the same two access sections.
const path = (j,length_nm) => ({length_nm,beta_rad_m:base.beta_rad_m[j],
  alpha_power_m_inv:base.alpha_power_m_inv[j]});
const cascade = ports({basis:'TE',wavelength_nm:1000,
  sections:[path(0,250),{S:base.S,source:'synthetic'},path(1,300)]});
moved.S.flat(2).forEach((x,i) => near(x,cascade.S.flat(2)[i]));
const reverse = {...moved,target_planes_nm:base.reference_planes_nm,absolute_error:0.01};
const restored = portdata(reverse);
restored.S.flat(2).forEach((x,i) => near(x,base.S.flat(2)[i]));
near(restored.max_amplitude_factor,Math.exp(0.6));
near(restored.absolute_error_bounds[1][1],0.01*Math.exp(0.6));

// Deliberately perturb measurement, delay, loss and length within the bounds.
const bounded = portdata({...reverse,extension_error_nm:[1,1],
  beta_error_rad_m:[1000,1000],alpha_error_power_m_inv:[100,100]});
const changed = portdata({...reverse,S:moved.S.map(r => r.map(([x,y]) => [x+0.01,y])),
  target_planes_nm:[1,999],beta_rad_m:base.beta_rad_m.map(x => x+1000),
  alpha_power_m_inv:base.alpha_power_m_inv.map(x => x+100)});
changed.S.forEach((r,i) => r.forEach(([x,y],j) =>
  check(Math.hypot(x-base.S[i][j][0],y-base.S[i][j][1])<=bounded.absolute_error_bounds[i][j])));
check(!portdata({...base,target_planes_nm:[250,700]}).after.passive);

// Directly consume a three-channel multiport fit. A lossless shift preserves gain.
const axes = [[one,zero,zero],[zero,one,zero],[zero,zero,one]];
const fit = multiport({channels:['L0','L1','R0'],source:'synthetic',wavelength_nm:1000,
  trials:axes.map((incident,i) => ({incident,outgoing:axes[(i+1)%3]}))});
const shift = portdata({...fit,reference_planes_nm:[0,0,50],target_planes_nm:[-20,-20,90],
  propagation_source:'synthetic',outward_sign:[-1,-1,1],beta_rad_m:[1e6,1.5e6,2e6]});
check(!shift.after.reciprocal && shift.after.unitary);
near(shift.before.max_power_gain,shift.after.max_power_gain);

// Table rows with wavelength-dependent constants can feed network directly.
const {wavelength_nm,S,...settings} = base;
const table = portdata({...settings,samples:[{wavelength_nm,S},{wavelength_nm:1100,S,beta_rad_m:[1e6,1e6]}]});
const predicted = network({...table,kind:'calculated',wavelengths_nm:[1000,1100]});
near(predicted.predictions[0].S[0][0][0],moved.S[0][0][0]);
near(predicted.predictions[1].S[0][0][0],0.6*Math.exp(-0.25)*Math.cos(0.5));
for (const options of [{outward_sign:[1,0]},{S:[[0,1],[1,0]]},{alpha_power_m_inv:[-1,0]},
  {beta_rad_m:[1]},{alpha_power_m_inv:[1e15,0]},{absolute_error:-1},
  {reference_planes_nm:[1,NaN]},{propagation_source:''}]) {
  let failed = false;
  try { portdata({...base,...options}); } catch(e) { failed = e instanceof TypeError || e instanceof RangeError; }
  check(failed);
}
