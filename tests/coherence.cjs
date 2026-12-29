'use strict';
const solve=require('../os_photonics/coherence.cjs');
const focus=require('../os_photonics/focus.cjs');

function near(a,b) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((v,i)=>near(a[i],v));
  } else if (!Number.isFinite(a) || Math.abs(a-b)>1e-11*Math.max(1,Math.abs(b)))
    throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('coherence assertion failed'); }
const z=[0,0], x=[1,0], y=[0,1], neg=[-1,0];
const base={method:'waves',wavelength_nm:600,dx_nm:200,dy_nm:200,z_nm:0};
const cases=[{weight:0.75,field:[[x,y]]},{weight:0.25,field:[[x,[0,-1]]]}];
const pair=solve({...base,modes:cases,pairs:[[0,1],[1,0],[0,0]]});
near(pair.intensity,[1,1]);
near(pair.pairs[0].mu,[0,-0.5]);
near(pair.pairs[1].trace,[0,0.5]);
near(pair.pairs[0].visibility,0.5);
near(pair.pairs[0].max_intensity,3);
near(pair.pairs[0].min_intensity,1);
near(pair.pairs[2].mu,x);

// Periodic three-pixel cell. Each displaced source contributes (-1+i)/3
// at the third sample. The relative phase governs the interference term.
const propagate=modes=>solve({...base,z_nm:150,modes}).intensity[2];
near(propagate([{weight:1,field:[[x,x,z]]}]),8/9);
near(propagate([{weight:1,field:[[x,neg,z]]}]),0);
near(propagate([{weight:1,field:[[x,z,z]]},{weight:1,field:[[z,x,z]]}]),4/9);
near(propagate([{weight:0.75,field:[[x,x,z]]},{weight:0.25,field:[[x,neg,z]]}]),6/9);

// Distinguish a coherent circular field from an equal incoherent mixture.
const vector=(a,b)=>({weight:1,ex:[[a]],ey:[[b]]});
const local=modes=>solve({...base,modes,pairs:[[0,0]]}).pairs[0].csd;
near(local([vector(x,y)]),[[x,[0,-1],z],[y,x,z],[z,z,z]]);
near(local([vector(x,z),vector(z,y)]),[[x,z,z],[z,x,z],[z,z,z]]);

const pupil={method:'focus',wavelength_nm:600,focal_length_nm:10000,na:0.8,
  points_nm:[[0,0,0],[30,-50,80]]};
const mode={weight:2,ex:[[x,x,x,x]],ey:[[z,z,z,z]]};
const reference=focus({...pupil,...mode});
const ensemble=solve({...pupil,modes:[mode,mode],pairs:[[1,1]]});
near(ensemble.pupil_power_w/reference.pupil_power_w,4);
near(ensemble.poynting_w_m2,reference.samples.map(p=>p.poynting_w_m2.map(v=>4*v)));
near(ensemble.pairs[0].trace,[ensemble.intensity[1],0]);

const dark=solve({...base,modes:[vector(z,z)],pairs:[[0,0]]});
check(dark.pairs[0].mu===null && dark.pairs[0].visibility===null);
for (const invalid of [{modes:[{...cases[0],weight:-1}]},{pairs:[[0,2]]},
  {modes:[cases[0],vector(x,z)]},{modes:[cases[0],{weight:1,field:[[x]]}]},
  {modes:[{...cases[0],wavelength_nm:500}]}]) {
  let threw=false;
  try { solve({...base,modes:cases,...invalid}); } catch { threw=true; }
  check(threw);
}
