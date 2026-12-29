'use strict';

const aslab = require('../os_photonics/aslab.cjs');
const modes = require('../os_photonics/modes.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected slab diagnostic');
}
const guide = {wavelength_nm:1000,n_core:2,n_bottom:1.45,n_top:1,thickness_nm:500};
for (const polarization of ['TE','TM']) {
  const te = polarization==='TE';
  const input = {...guide,polarization};
  const x_nm = [-901,-400,-250,-100,0,57,250,650];
  const same = aslab({...input,n_top:1.45,x_nm});
  const reference = modes({...input,n_clad:1.45,x_nm});
  near(same.modes.length,reference.modes.length);
  same.modes.forEach((m,i) => {
    const r = reference.modes[i];
    near(m.n_eff,r.n_eff);
    near(m.core_fraction,r.core_fraction);
    for (const key of Object.keys(r.fields)) {
      m.fields[key].flat().forEach((v,k) => near(v,r.fields[key].flat()[k],1e-8));
    }
  });

  const slab = aslab({...input,thickness_nm:900,x_nm:[-450.000001,-450,450,450.000001]});
  const swapped = aslab({...input,n_top:1.45,n_bottom:1,thickness_nm:900});
  near(slab.modes.length,3);
  slab.modes.forEach((m,i) => {
    near(m.n_eff,swapped.modes[i].n_eff);
    near(m.top_fraction,swapped.modes[i].bottom_fraction);
    near(m.core_fraction+m.top_fraction+m.bottom_fraction,1);
    // Propagate a unit value and lower Robin derivative through the core.
    // Check the upper Robin condition without reusing either phase shift.
    const h = Math.sqrt(4-m.n_eff**2);
    const b = Math.sqrt(m.n_eff**2-1.45**2)*(te ? 1 : 4/1.45**2);
    const t = Math.sqrt(m.n_eff**2-1)*(te ? 1 : 4);
    const angle = 2*Math.PI*0.9*h;
    const value = Math.cos(angle)+b*Math.sin(angle)/h;
    const derivative = b*Math.cos(angle)-h*Math.sin(angle);
    near(derivative+t*value,0,1e-10);
    const scalar = te ? m.fields.E_V_m : m.fields.H_A_m;
    const longitudinal = te ? m.fields.Hz_A_m : m.fields.Ez_V_m;
    for (const [a,c] of [[0,1],[3,2]]) {
      near(scalar[a][0]/scalar[c][0],1,2e-8);
      near(longitudinal[a][1]/longitudinal[c][1],1,2e-8);
    }
  });

  const cutoff = slab.fundamental_cutoff_nm;
  check(cutoff>0);
  near(aslab({...input,thickness_nm:cutoff-0.001}).modes.length,0);
  near(aslab({...input,thickness_nm:cutoff+0.001}).modes.length,1);
  check(aslab({...input,thickness_nm:cutoff}).warnings.length>0);
  // Midpoints at 0.5 nm pitch avoid sampling the TM jump on an interface.
  const dense = Array.from({length:24000},(_,i) => (i-11999.5)*0.5);
  for (const {fields} of aslab({...input,x_nm:dense}).modes) {
    const flux = fields.E_V_m.reduce((s,[e],i) => s+e*fields.H_A_m[i][0],0);
    near((te ? -1 : 1)*flux*0.5*0.5e-9,1,1e-6);
  }
}
for (const options of [{n_top:2},{n_bottom:[1,0.01]},{polarization:'TEM'},{x_nm:[Infinity]}]) {
  let failed = false;
  try { aslab({...guide,polarization:'TE',...options}); } catch(e) { failed=e instanceof RangeError; }
  check(failed);
}
