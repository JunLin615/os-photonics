'use strict';

const coupler = require('../os_photonics/coupler.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected coupler diagnostic');
}
const mask = Array.from({length:13},(_,j) =>
  Array.from({length:19},(_,i) => Number(Math.abs(j-6)<=2 && Math.abs(Math.abs(i-9)-3)<=1)));
const base = {wavelengths_nm:[1000],length_nm:50000,spacing_nm:500,n_core:1.47,n_clad:1.45,core_mask:mask};
const solve = options => coupler({...base,...options}).samples[0];
const pair = solve({refine:true});
check(pair.status==='solved' && pair.refined.status==='solved');
check(pair.localization>0.95 && pair.localization<=1);
near(pair.mesh_delta.cross_power,Math.abs(pair.refined.cross_power-pair.cross_power));
check(pair.mesh_delta.differential_phase_rad>pair.phase_residual_scale_rad);
near(pair.through_power+pair.cross_power,1);

// Recombine even and odd phasors independently, including common phase.
for (const k of [0,1]) {
  const wave = k === 0 ? Math.cos : Math.sin;
  const even = wave(2*Math.PI*base.length_nm*pair.even_n/1000);
  const odd = wave(2*Math.PI*base.length_nm*pair.odd_n/1000);
  near(pair.through[k],(even+odd)/2);
  near(pair.cross[k],(even-odd)/2);
}
near(solve({length_nm:0}).cross_power,0);
const swap = solve({length_nm:pair.coupling_length_nm});
near(swap.cross_power,1);
check(swap.through_over_cross_dB===null);
near(solve({length_nm:pair.beat_length_nm}).through_power,1);
near(solve({length_nm:pair.coupling_length_nm/2}).through_over_cross_dB,0);

const scan = coupler({...base,wavelengths_nm:[800,1000,1500],
  n_core:{source:'synthetic',samples:[[900,1.471,0],[1500,1.465,0]]}});
check(scan.solved_count===1 && scan.samples[0].status==='outside_material_domain');
near(scan.samples[1].coupling_length_nm,pair.coupling_length_nm,1e-6);
check(scan.samples[2].status==='missing_bound_pair');
check(solve({max_iterations:1}).status==='unresolved_pair');
check(solve({n_core:2}).status==='unsupported_contrast');

// The second mode of this tall pair is odd in y rather than x.
const tall = Array.from({length:21},(_,j) =>
  Array.from({length:13},(_,i) => Number(j>=2 && j<19 && Math.abs(Math.abs(i-6)-2)<=1)));
check(solve({core_mask:tall}).status==='parity_mismatch');
for (const cells of [[[6,5]], [[6,9]], [[1,1],[1,17]]]) {
  const core_mask = mask.map(row => row.slice());
  cells.forEach(([j,i]) => { core_mask[j][i] = 1-core_mask[j][i]; });
  let failed = false;
  try { solve({core_mask}); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
