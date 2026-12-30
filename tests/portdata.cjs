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

// External reflection = 0.6 + (0.8i)^2 * D/(1 - 0.6 D).
// A device reflector D=0.5 therefore looks like 1/7 at the probe.
const probe={wavelength_nm:1000,source:'synthetic probe',propagation_source:'fixture calibration',
  channels:['P'],outward_sign:[-1],reference_planes_nm:[-10],target_planes_nm:[0],
  S:[[[1/7,0]]],absolute_error:.001,fixtures:[{source:'synthetic mirror',channel:'P',
    wavelength_nm:1000,reference_planes_nm:[-10,0],S:base.S,absolute_error:0}]};
const recovered=portdata(probe);
check(recovered.status==='solved'&&recovered.after.passive);
near(recovered.S[0][0][0],.5);
near(recovered.S[0][0][1],0);
for (const sign of [-1,1]) {
  const m=1/7+sign*.001;
  const d=(.6-m)/(1-.6*m);
  check(Math.abs(d-.5)<=recovered.S_error_frobenius_bound+1e-14);
}

// Distinct asymmetric probes around a two-port, using the independent
// star product in left-to-right order. Reverse both right probe indices.
const left=[[[.12,.03],[.5,.1]],[[.43,-.2],[-.1,.2]]];
const right=[[[.08,-.1],[.34,.4]],[[.25,.3],[.17,.06]]];
const device=[[[.18,.03],[.4,-.2]],[[.43,.14],[-.21,.04]]];
function instrument(l,d,r) {
  return ports({basis:'TE',wavelength_nm:1000,
    sections:[l,d,r].map(S=>({source:'synthetic independent cascade',S}))}).S;
}
const reflected={...probe,channels:['L','R'],reference_planes_nm:[-10,40],
  target_planes_nm:[0,30],outward_sign:[-1,1],S:instrument(left,device,right),
  fixtures:[{...probe.fixtures[0],channel:'L',S:left,absolute_error:.0005},
    {...probe.fixtures[0],channel:'R',reference_planes_nm:[40,30],
     S:right.slice().reverse().map(row=>row.slice().reverse()),absolute_error:.0005}]};
const two=portdata(reflected);
check(two.status==='solved'&&two.after.passive&&!two.after.reciprocal);
two.S.flat(2).forEach((v,i)=>near(v,device.flat(2)[i]));
const perturb=M=>M.map(row=>row.map(([x,y])=>[x+.0003,y-.0004]));
const biased=portdata({...reflected,S:perturb(reflected.S),
  fixtures:reflected.fixtures.map(f=>({...f,S:perturb(f.S)}))});
const error=Math.hypot(...biased.S.flat(2).map((v,i)=>v-device.flat(2)[i]));
check(error>.001&&error<biased.S_error_frobenius_bound);

// A nearly opaque fixture can hide a zero device launch inside the
// measurement error, even with a finite transmission calibration.
const weak={...probe.fixtures[0],S:[[zero,[.1,0]],[[.1,0],[.5,0]]]};
const hidden=portdata({...probe,S:[[[-.0199,0]]],fixtures:[weak]});
check(hidden.status==='unresolved'&&hidden.S===null&&hidden.launch_error_bound>hidden.min_launch_singular_value);
check(portdata({...probe,fixtures:[{...weak,absolute_error:.1}]}).status==='unresolved');
for (const patch of [{absolute_error:-1},{beta_rad_m:[1]},{fixtures:[]},
    {fixtures:[{...weak,wavelength_nm:999}]},{fixtures:[{...weak,reference_planes_nm:[0,-10]}]}]) {
  let failed=false;
  try {portdata({...probe,...patch});} catch {failed=true;}
  check(failed);
}
