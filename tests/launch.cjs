'use strict';

const launch = require('../os_photonics/launch.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected launch diagnostic');
}
const guide = {wavelength_nm:1000,n_core:1.6,n_clad:1.45,thickness_nm:800,polarization:'TE'};
const beam = {waist_nm:1800,power_W_m:1,medium_n:1.5};
const solve = (beams,options) => launch({...guide,beams,...options});

const centered = solve([beam]);
near(centered.net_W_m,1);
near(centered.modes[1].forward_W_m,0);
const n = centered.modes[0].n_eff;
const matched = solve([{...beam,medium_n:n}]);
near(matched.modes[0].backward_W_m,0);
near(centered.modes[0].backward[0]/centered.modes[0].forward[0],(n-1.5)/(n+1.5));

// A matched counterpropagating pair carries zero net flux and nonzero
// modal powers. A coherent co-propagating pair instead quadruples power.
const pair = solve([{...beam,medium_n:n},{...beam,medium_n:n,direction:'backward',phase_rad:Math.PI/2}]);
near(pair.net_W_m,0);
near(pair.modes[0].forward[0],matched.modes[0].forward[0]);
near(pair.modes[0].backward[1],matched.modes[0].forward[0]);
near(solve([beam,beam]).net_W_m,4);
near(solve([beam,{...beam,phase_rad:Math.PI}]).net_W_m,0);
const tilted = solve([{...beam,angle_deg:5}]);
near(tilted.modes[1].forward[0],0);
check(tilted.modes[1].forward[1]>0);

// Position the two dielectric boundaries between spatial samples.
// Test both propagation directions and nontrivial phase for TE and TM.
for (const polarization of ['TE','TM']) {
  const input = [{...beam,offset_nm:350,phase_rad:0.32,angle_deg:-5},
    {...beam,offset_nm:-700,angle_deg:3,power_W_m:0.4,direction:'backward'}];
  const result = solve(input,{polarization,intervals:8192,half_width_nm:400*4096/160.5});
  for (const m of result.modes) {
    check(m.forward_disagreement<2e-6 && m.backward_disagreement<2e-6);
    check(m.spectral.forward_delta<1e-9 && m.spectral.backward_delta<1e-9);
  }
}
const clipped = solve([beam],{half_width_nm:500});
check(clipped.warnings.length>0 && clipped.modes[0].forward_disagreement>0.05);
for (const beams of [[],[beam,beam,beam],[{...beam,waist_nm:-1}],[{...beam,angle_deg:90}]]) {
  let failed = false;
  try { solve(beams); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
