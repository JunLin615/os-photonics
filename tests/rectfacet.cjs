'use strict';
const rectfacet=require('../os_photonics/rectfacet.cjs');
function check(ok) { if (!ok) throw Error('unexpected rectangular interface result'); }
function near(a,b) { if (!(Math.abs(a-b)<1e-8)) throw Error(a+' vs '+b); }
const input={wavelength_nm:1000,box_nm:[1750,1250],polarization:'Ex',harmonics:3,
  left:{core_nm:[750,250],n_core:2,n_clad:1.45},
  right:{core_nm:[500,250],n_core:1.8,n_clad:1.45}};
const r=rectfacet(input);

for (const q of [r.base,r.fine]) {
  check(q.max_power_gain<1 && q.reciprocity_error<1e-9);
  for (const v of [q.from_left,q.from_right]) {
    near(v.selected_T+v.selected_R+v.other_T+v.other_R,1);
    check(v.other_T>0.02 && v.other_R>0 && v.continuity<1e-10);
  }
}
check(r.fine.from_left.transmission[1]>1e-5 && r.change.selected_T_delta< -0.01);

// Exchanging transverse axes exchanges parity sectors. Channel phases
// are pinned to the same leading magnetic coefficient on each side.
const flip=q=>({...q,core_nm:q.core_nm.slice().reverse()});
const swap=rectfacet({...input,box_nm:[1250,1750],polarization:'Ey',
  left:flip(input.left),right:flip(input.right)});
r.fine.S.flat(2).forEach((x,i)=>near(x,swap.fine.S.flat(2)[i]));
const same=rectfacet({...input,right:input.left});
near(same.fine.S[1][0][0],1);
near(same.fine.from_left.reflected_W,0);
near(same.fine.from_left.other_T,0);

// A homogeneous TE01/10 step has the exact admittance beta/(k0 Z0).
// Using bulk n instead would miss the waveguide cutoff correction.
const hom=n=>({core_nm:[300,300],n_core:n,n_clad:n});
for (const polarization of ['Ex','Ey']) {
  const q=rectfacet({...input,left:hom(1.6),right:hom(1.1),polarization});
  const u=500/(polarization==='Ex'?1250:1750);
  const a=Math.sqrt(1.6**2-u*u),b=Math.sqrt(1.1**2-u*u);
  near(q.fine.S[0][0][0],(a-b)/(a+b));
  near(q.fine.S[1][1][0],(b-a)/(a+b));
  near(q.fine.S[1][0][0],2*Math.sqrt(a*b)/(a+b));
  near(q.fine.from_left.other_T,0);
  near(q.change.selected_T_delta,0);
}
for (const bad of [{right:hom(0.25)},{left:hom(1.2)},{harmonics:6},{polarization:'TE'}]) {
  let fail=false;
  try {rectfacet({...input,...bad});} catch {fail=true;}
  check(fail);
}
