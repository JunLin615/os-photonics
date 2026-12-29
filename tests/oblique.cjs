'use strict';
const solve=require('../os_photonics/oblique.cjs');
const film=require('../os_photonics/film.cjs');
const normal=require('../os_photonics/anisotropic.cjs');
const zero=[0,0];
function near(actual,expected,tol=2e-11) {
  if (Array.isArray(expected)) {
    if (actual.length!==expected.length) throw Error('shape mismatch');
    expected.forEach((v,i)=>near(actual[i],v,tol));
  } else if (!Number.isFinite(actual) || Math.abs(actual-expected)>tol)
    throw Error('expected '+expected+', got '+actual);
}
function cis(phase) { return [Math.cos(phase),Math.sin(phase)]; }
function product([a,b],[c,d]) { return [a*c-b*d,a*d+b*c]; }

const base={wavelength_nm:600,incident_n:1.5,substrate_n:1.5,angle_deg:35};
const layer={n_o:1.5,n_e:1.7,axis:[1,1,1],thickness_nm:100};
// Propagating and evanescent exit ports with passive isotropic layers.
for (const substrate_n of [1,1.4]) {
  const input={...base,substrate_n,angle_deg:52,
    layers:[{n:1.25,thickness_nm:50},{n:[2,0.1],thickness_nm:120}]};
  const ref=['p','s'].map(polarization=>film({...input,polarization}));
  const result=solve({...input,layers:input.layers.map(l=>({...layer,n_o:l.n,n_e:l.n,
    thickness_nm:l.thickness_nm}))});
  for (const key of ['r','t']) near(result[key],[[ref[0][key],zero],[zero,ref[1][key]]]);
  for (const key of ['R','T','A']) near(result[key],ref.map(p=>p[key]));
  near(result.layer_A,input.layers.map((_,i)=>ref.map(p=>p.fields[i].A)));
}

const flat={...base,angle_deg:0,layers:[
  {n_u:[1.8,0.07],n_v:1.35,axis_deg:22,thickness_nm:120},
  {n_u:1.5,n_v:[1.9,0.02],axis_deg:-44,thickness_nm:75}]};
const known=normal(flat);
const recovered=solve({...flat,layers:flat.layers.map(l=>({
  n_e:l.n_u,n_o:l.n_v,axis:[...cis(l.axis_deg*Math.PI/180),0],thickness_nm:l.thickness_nm}))});
for (const key of ['r','t','R','T','layer_A']) near(recovered[key],known[key]);

// Both forward modes see n_o when the optic axis is parallel to k.
const theta=base.angle_deg*Math.PI/180;
const parallel=solve({...base,layers:[{...layer,axis:[Math.sin(theta),0,Math.cos(theta)]}]});
const phase=cis(2*Math.PI*1.5*Math.cos(theta)*100/600);
near(parallel.r,[[zero,zero],[zero,zero]]);
near(parallel.t,[[phase,zero],[zero,phase]]);

// In the incidence plane the extraordinary generator has an odd scalar
// shift -s eps_xz/eps_zz. Reversing s changes only that propagation phase.
const tilted={...base,layers:[{...layer,axis:[1,0,1]}]};
const pos=solve(tilted), neg=solve({...tilted,angle_deg:-35});
const ratio=(1.7**2-1.5**2)/(1.7**2+1.5**2);
near(pos.t[0][0],product(neg.t[0][0],cis(-2*1.5*Math.sin(theta)*ratio*2*Math.PI*100/600)));
near(pos.r,neg.r);

const mixed=solve({...base,incident_n:1,layers:[layer]});
near(mixed.A,zero);
near(mixed.balance_error,zero);
if (!(Math.hypot(...mixed.t[0][1])>0.01)) throw Error('missing polarization conversion');

for (const [invalid,reason] of [
  [{layers:[{...layer,axis:[0,0,0]}]},'axis'],
  [{layers:[{...layer,n_o:[1.5,0.4],thickness_nm:10000}]},'ill-conditioned'],
  [{substrate_n:[1.5,0.2]},'ports']]) {
  let message='';
  try { solve({...base,...invalid}); } catch(e) { message=e.message; }
  if (!message.includes(reason)) throw Error('expected '+reason+', got '+message);
}
