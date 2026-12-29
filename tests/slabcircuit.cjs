'use strict';
const slabcircuit=require('../os_photonics/slabcircuit.cjs');
const slabopen=require('../os_photonics/slabopen.cjs');
const guideopen=require('../os_photonics/guideopen.cjs');
function check(ok) { if (!ok) throw Error('open port comparison failed'); }
function near(x,y) { if (!(Math.abs(x-y)<1e-9)) throw Error(x+' vs '+y); }
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const phase=x=>[Math.cos(x),Math.sin(x)];
const same=(a,b)=>a.forEach((x,i)=>near(x,b[i]));
const input={wavelength_nm:1000,n_core:1.6,n_clad:1,n_defect:1.8,thickness_nm:300,
  length_nm:200,core_cells:3,length_cells:3,gap_cells:2,padding_cells:[]};
const r=slabcircuit(input);
const pair=r.pair.mesh;

check(r.status==='resolved' && r.pair.status==='resolved');
const c=r.component;
near((c.radiation_even+c.radiation_odd)/2,c.radiation_single);
check(c.max_power_gain<1 && c.radiation_even>0.02 && c.radiation_odd<0.001);
same(c.S[0][1],r.single.mesh.t);
same(c.S[1][1],r.single.mesh.r);

// Scalar round-trip summation with both feedback directions.
const [a,b]=c.S[0],p=phase(c.guided_phase_rad_nm*r.pair.gap_nm);
const [x,y]=mul(mul(a,p),mul(a,p)),d=(1-x)**2+y*y;
const t=mul(mul(mul(b,b),p),[(1-x)/d,y/d]);
same(pair.guided.t,t);
same(pair.guided.r,mul(mul(t,p),a).map((v,i)=>v+a[i]));
for (const q of [pair.full,pair.guided,pair.propagating]) near(q.R+q.T+q.radiation,1);
check(pair.radiation_feedback.T_delta>0.005 && pair.evanescent_feedback.T_delta>0.004);
near(pair.radiation_feedback.T_delta+pair.evanescent_feedback.T_delta,pair.total.T_delta);

// Adjacent identical perturbations must give the unsplit device.
const joined=slabcircuit({...input,gap_cells:0});
const whole=slabopen({...input,length_nm:400,length_cells:6});
for (const k of ['base','mesh']) {
  const q=joined.pair[k].full;
  same(q.t,whole[k].t);
  same(q.r,whole[k].r);
  near(q.radiation,whole[k].radiation);
}

// A gap explicitly included as rows in the independent one-site solver.
const narrow={...input,core_cells:1,thickness_nm:100,panels:512};
const q=slabcircuit(narrow).pair.base.full;
const ref=guideopen({...narrow,spacing_nm:100,dz_nm:200/3,
  defect_indices:[1.8,1.8,1.8,1.6,1.6,1.8,1.8,1.8]});
check(q.status==='resolved' && ref.status==='resolved');
for (const key of ['r','t']) same(q[key],mul(phase(ref.phase_step_rad),ref[key]));
near(q.radiation,ref.radiation);

const uniform=slabcircuit({...input,n_defect:{source:'synthetic',
  samples:[[900,1.5,0],[1100,1.7,0]]}});
near(uniform.pair.mesh.full.T,1);
near(uniform.pair.mesh.total.t_error,0);
near(uniform.component.materials.n_defect,1.6);
check(slabcircuit({...input,panels:16}).component===null);
for (const bad of [{channels:['a','a']},{gap_cells:-1},{n_clad:[1,0.05]}]) {
  let failed=false;
  try {slabcircuit({...input,...bad});} catch {failed=true;}
  check(failed);
}
