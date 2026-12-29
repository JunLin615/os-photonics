'use strict';

const facet = require('../os_photonics/facet.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected facet diagnostic');
}
const left = {n_core:1.6,n_clad:1.45,thickness_nm:800};
const right = {n_core:1.55,n_clad:1.45,thickness_nm:700};
const base = {wavelength_nm:1000,width_nm:6000,terms:24,left,right};
const uniform = n => ({n_core:n,n_clad:n,thickness_nm:1000});

// Homogeneous walls separate into independent TE channels. Check amplitude
// and power at the actual transverse wavevector, including odd parity.
for (const order of [0,1,2]) {
  const x = facet({...base,left:uniform(1),right:uniform(1.5),order});
  const sx = (order+1)/12;
  const a = Math.sqrt(1-sx*sx), b = Math.sqrt(2.25-sx*sx);
  const r = (a-b)/(a+b);
  near(x.reflected[Math.floor(order/2)].field[0],r);
  near(x.R,r*r);
  near(x.T,4*a*b/(a+b)**2);
  near(x.box_power,1);
  check(x.approximate_fresnel===null);
}
const tir = facet({...base,left:uniform(1.5),right:uniform(1),order:12});
near(tir.R,1);
near(tir.T,0);
check(tir.transmitted[6].amplitude===null);

for (const order of [0,1]) {
  const same = facet({...base,right:left,order});
  near(same.R,0);
  near(same.guided_T,1);
  near(same.approximate_fresnel.overlap,1);
}
const step = facet({...base,refine:true});
const reverse = facet({...base,left:right,right:left});
for (const k of [0,1]) near(step.transmitted[0].amplitude[k],reverse.transmitted[0].amplitude[k]);
near(step.guided_T+step.guided_R+step.box_power,1);
check(step.box_power>0.005 && step.residual_relative<1e-12);
check(step.reflected.some(m => m.kind==='evanescent' && Math.hypot(...m.field)>1e-6));
check(step.transmitted.filter(m => m.kind==='evanescent').every(m => m.power===0));
check(step.checks[0].delta_guided_T<1e-5 && step.checks[1].delta_guided_T<3e-4);
const finer = facet({...base,terms:48});
check(Math.abs(finer.incident_n_eff-step.approximate_fresnel.incident_n_eff)
  < Math.abs(step.incident_n_eff-step.approximate_fresnel.incident_n_eff)/3);
near(step.approximate_fresnel.overlap,0.99479759,1e-7);
for (const options of [{polarization:'TM'},{terms:3},{width_nm:500},{order:4}]) {
  let failed = false;
  try { facet({...base,...options}); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
