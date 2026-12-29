'use strict';

const dispersion = require('../os_photonics/dispersion.cjs');
const modes = require('../os_photonics/modes.cjs');
function near(x,y,tol=1e-12) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected mode or derivative status');
}

const slab = {wavelengths_nm:[1000], thickness_nm:500, n_core:2, n_clad:1.45, polarization:'TE'};
const table = (a,b) => ({source:'synthetic',samples:[[900,a,0],[1100,b,0]]});
// TE variational identity from the mode integral of d(k0^2 n^2)/d(k0).
for (const order of [0,1]) {
  const {core_fraction:f,n_eff} = modes({...slab,wavelength_nm:1000}).modes[order];
  const sample = dispersion({...slab,order,n_core:table(2.01,1.99),n_clad:table(1.47,1.43)}).samples[0];
  near(sample.n_eff,n_eff);
  near(sample.n_group,(2*2.1*f + 1.45*1.65*(1-f))/n_eff);
}

for (const polarization of ['TE','TM']) {
  // Scale all indices with wavelength. V and ratio are constant, so beta is constant.
  const fixed = dispersion({...slab,polarization,wavelengths_nm:[940,1050],
    n_core:table(1.8,2.2), n_clad:table(0.9,1.1)});
  for (const s of fixed.samples) near(s.n_group,0);
  near(fixed.samples[0].beta_rad_m,fixed.samples[1].beta_rad_m,1e-7);

  const sample = dispersion({...slab,polarization,order:1,
    n_core:table(2.01,1.99), n_clad:table(1.47,1.43)}).samples[0];
  const [a,b] = sample.checks;
  check(b.abs_delta < a.abs_delta/3);
  near((4*b.n_group-a.n_group)/3,sample.n_group,1e-9);
}

const tracked = dispersion({...slab,n_core:Math.SQRT2,n_clad:1,order:1,
  wavelengths_nm:[999.8,1100,900]});
check(tracked.samples[0].checks[0].upper === 'cutoff');
check(tracked.samples[1].status === 'cutoff' && tracked.samples[1].n_eff === null);
check(tracked.samples[2].status === 'guided');

const kink = dispersion({...slab,wavelengths_nm:[899,900,999.8,1000,1100],
  n_core:{source:'synthetic',samples:[[900,2.1],[1000,2],[1100,2.05]]}});
check(kink.samples[0].status === 'outside_material_domain');
check(kink.samples[2].checks[0].status === 'crosses_table_knot');
for (const i of [1,3,4]) {
  check(kink.samples[i].n_group === null && kink.samples[i].n_eff > 1.45);
}
check(dispersion({...slab,n_core:1}).samples[0].status === 'no_index_guidance');
for (const options of [{n_clad:table(1,0)}, {step_nm:0}, {order:0.1},
  {n_core:{source:'synthetic',samples:[[900,2,0.1],[1100,2,0]]}}]) {
  let failed = false;
  try { dispersion({...slab,...options}); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
