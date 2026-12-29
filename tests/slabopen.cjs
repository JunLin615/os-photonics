'use strict';
const slabopen=require('../os_photonics/slabopen.cjs');
const guideopen=require('../os_photonics/guideopen.cjs');
function check(ok) { if (!ok) throw Error('unexpected fixed-geometry scattering result'); }
function near(x,y,t=1e-9) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const input={wavelength_nm:1000,n_core:1.6,n_clad:1,n_defect:1.8,thickness_nm:300,
  length_nm:200,core_cells:3,length_cells:3,padding_cells:[3,6,10]};
const r=slabopen(input);

check(r.status==='resolved');
const twice=slabopen({...input,core_cells:6,length_cells:6,padding_cells:[]});
check(twice.status==='resolved');
near(r.mesh.radiation,twice.base.radiation);
const error=x=>Math.abs(x.transverse_n_eff-r.analytic_n_eff);
check(error(r.mesh)<error(r.base)/3.7 && error(twice.mesh)<error(r.mesh)/3.7);
check(twice.comparison.t_error<r.comparison.t_error/3.7);
check(Math.abs(twice.comparison.radiation_delta)<Math.abs(r.comparison.radiation_delta)/3.7);
for (const v of [r.base,r.mesh,twice.mesh]) {
  near(v.balance_error,0);
  check(v.radiation>0.014 && v.closure_error<1e-7);
}
check(r.boxes.every(b=>b.unitarity_error<1e-10));
check(r.boxes[0].radiation<1e-14 && r.boxes[2].radiation>2*r.base.radiation);

// Identity segment phase uses the physical length including half cells.
const uniform=slabopen({...input,n_defect:input.n_core,padding_cells:[3]});
for (const v of [uniform.base,uniform.mesh]) {
  near(v.R,0);
  near(v.radiation,0);
  near(v.t[0],Math.cos(v.phase_step_rad*v.length_cells));
  near(v.t[1],Math.sin(v.phase_step_rad*v.length_cells));
}
near(uniform.boxes[0].T,1);

// Independent rank-one guide and its different reference plane convention.
const single=slabopen({...input,core_cells:1,thickness_nm:100,panels:512,padding_cells:[]});
const old=guideopen({...input,spacing_nm:100,dz_nm:200/3,defect_indices:[1.8,1.8,1.8],padding_cells:[]});
check(old.status==='resolved' && single.status==='resolved');
near(single.base.radiation,old.radiation);
for (const key of ['r','t']) {
  const [a,b]=old[key], angle=old.phase_step_rad;
  near(single.base[key][0],a*Math.cos(angle)-b*Math.sin(angle));
  near(single.base[key][1],a*Math.sin(angle)+b*Math.cos(angle));
}
const coarse=slabopen({...input,panels:16});
check(coarse.status==='unresolved' && coarse.comparison===null);
for (const bad of [{n_core:2},{length_cells:0},{core_cells:17},{padding_cells:[20]}]) {
  let failed=false;
  try {slabopen({...input,...bad});} catch {failed=true;}
  check(failed);
}
