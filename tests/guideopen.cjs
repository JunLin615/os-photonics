'use strict';
const guideopen=require('../os_photonics/guideopen.cjs');
function check(v) { if (!v) throw Error('unexpected open guide result'); }
function near(x,y,t=1e-9) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const input={wavelength_nm:1000,spacing_nm:100,dz_nm:50,n_core:2,n_clad:1,
  defect_indices:[2.3,2.3],padding_cells:[3,6,10,18]};
const r=guideopen(input);

check(r.status==='resolved' && r.radiation>0.01);
near(r.balance_error,0);
near(r.guided_weight+r.continuum_weight,1);
near(r.boxes[0].radiation,0);
check(r.boxes[1].radiation>r.radiation && r.boxes[2].radiation<r.radiation);
check(r.boxes.every(b=>b.unitarity_error<1e-10));
const fine=guideopen({...input,panels:1024,padding_cells:[]});
near(r.radiation,fine.radiation,2e-10);
near(r.r[0],fine.r[0],2e-10);
const solve=defect_indices=>guideopen({...input,defect_indices,padding_cells:[]});
const uniform=solve([2,2,2]);
near(uniform.T,1);
near(uniform.radiation,0);
near(uniform.t[1],Math.sin(2*uniform.phase_step_rad));
const direct=solve([1.5,2.4,2.1]), mirror=solve([2.1,2.4,1.5]);
near(direct.t[0],mirror.t[0]);
near(direct.t[1],mirror.t[1]);
near(direct.balance_error,0);

// Independent Fourier integral along z for one changed site.
// Solve the transverse infinite chain at each axial momentum, subtract
// the guided pole before midpoint quadrature, then restore its residue.
const single=solve([2.3]);
const K=(2*Math.PI*50/1000)**2, a=0.25, V=3*K, change=(2.3**2-4)*K;
const decay=Math.asinh(V/(2*a)), weight=Math.tanh(decay);
const lambda=K+2*a*(Math.cosh(decay)-1);
const gain=weight/Math.sqrt(lambda*(4-lambda));
let real=0, imag=-gain;
const N=100000;
for (let i=0;i<N;i++) {
  const q=Math.PI*(i+0.5)/N;
  const u=4*Math.sin(q/2)**2, b=K-u;
  const x=V-(b<0?Math.sqrt(-b*(4*a-b)):0);
  const y=b>0?Math.sqrt(b*(4*a-b)):0;
  real+=(x/(x*x+y*y)-weight/(lambda-u))/N;
  imag-=y/(x*x+y*y)/N;
}
const x=1+change*real, y=change*imag;
near(single.r[0],gain*change*y/(x*x+y*y),1e-7);
near(single.r[1],gain*change*x/(x*x+y*y),1e-7);
near(single.radiation_left,single.radiation_right);

const weak=guideopen({...input,n_core:1.02,panels:16,padding_cells:[2]});
check(weak.status==='unresolved' && weak.boxes[0].status==='no_bound_candidate');
for (const invalid of [{spacing_nm:600},{n_core:1},{defect_indices:[]},{panels:15}]) {
  let failed=false;
  try {guideopen({...input,...invalid});} catch {failed=true;}
  check(failed);
}
