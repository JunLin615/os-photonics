'use strict';
const solve = require('../os_photonics/anisotropic.cjs');
const film = require('../os_photonics/film.cjs');
const base = {wavelength_nm:600, substrate_n:1};
const plate = {n_u:2, n_v:1, axis_deg:45, thickness_nm:300};
function near(a,b) {
  if (Array.isArray(b)) {
    if (a.length !== b.length) throw Error('shape mismatch');
    b.forEach((v,i) => near(a[i],v));
  } else if (!(Math.abs(a-b) < 2e-12)) throw Error('expected '+b+', got '+a);
}

const zero = [0,0], one = [1,0];
// u has one full cycle, v has half a cycle. Both are reflectionless.
const swap = solve({...base,layers:[plate]});
near(swap.t,[[zero,one],[one,zero]]);
near(swap.R,[0,0]);
near(swap.T,[1,1]);
near(swap.A,[0,0]);

// Complex-index isotropic limit, including substrate admittance.
const isotropic = {wavelength_nm:532,incident_n:1.2,substrate_n:[1.5,0.04],
  layers:[{n:1.43,thickness_nm:90},{n:[2,0.35],thickness_nm:45}]};
const ref = film({...isotropic,polarization:'s'});
const same = solve({...isotropic,layers:isotropic.layers.map(({n,thickness_nm},i) =>
  ({n_u:n,n_v:n,axis_deg:25+41*i,thickness_nm}))});
near(same.r,[[ref.r,zero],[zero,ref.r]]);
near(same.t,[[ref.t,zero],[zero,ref.t]]);
near(same.layer_A,ref.fields.map(l => [l.A,l.A]));
near(same.T,[ref.T,ref.T]);

// Rotated dissipative slab, analytical Jones rotation of scalar solutions.
const lossy = {...plate,n_u:[2,0.15],thickness_nm:127};
const modes = [lossy.n_u,lossy.n_v].map(n => film({...base,polarization:'p',
  layers:[{n,thickness_nm:lossy.thickness_nm}]}));
const rotated = solve({...base,layers:[lossy]});
for (const key of ['r','t']) {
  const half = sign => modes[0][key].map((v,i) => (v+sign*modes[1][key][i])/2);
  near(rotated[key],[[half(1),half(-1)],[half(-1),half(1)]]);
}
near(rotated.A,[modes[0].A/2,modes[0].A/2]);

// In equal outer media, reciprocity transposes transmission on reversal.
const layers = [lossy,{...plate,axis_deg:12,thickness_nm:92},
  {...plate,axis_deg:75,n_v:1.7,thickness_nm:81}];
const f = solve({...base,layers}), b = solve({...base,layers:[...layers].reverse()});
near(f.t,[[b.t[0][0],b.t[1][0]],[b.t[0][1],b.t[1][1]]]);
near(f.r[0][1],f.r[1][0]);
near(f.balance_error,[0,0]);
near(f.layer_A.slice(1),[[0,0],[0,0]]);
if (!(Math.hypot(...f.t[0][1].map((v,i) => v-f.t[1][0][i])) > 0.1)) throw Error('degenerate reciprocity case');

const thick = solve({...base,layers:[{...lossy,n_v:[1,0.5],thickness_nm:1e7}]});
near(thick.T,[0,0]);
near(thick.balance_error,[0,0]);
for (const invalid of [{angle_deg:10},{incident_n:[1,0.2]},{layers:[{...plate,n_u:[2,-0.5]}]}]) {
  let threw = false;
  try { solve({...base,...invalid}); } catch { threw = true; }
  if (!threw) throw Error('accepted invalid input');
}
