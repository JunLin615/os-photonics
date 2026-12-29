'use strict';
const guidebox=require('../os_photonics/guidebox.cjs');
const guide2d=require('../os_photonics/guide2d.cjs');
function check(v) { if (!v) throw Error('unexpected box scattering'); }
function near(x,y,t=1e-10) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const p=[1,1,1,2,2,1,1,1],q=p.slice();
q[5]=2.3;
const input={wavelength_nm:1000,polarization:'TE',spacing_nm:100,dz_nm:50,
  index_grid:[p,q,p],gap_steps:[0,1,4,12,24]};
const r=guidebox(input);

check(r.channels.length===2 && r.reciprocal && r.unitary);
const atOne=r.pairs[1];
near(atOne.complex_errors[1][0],0.90453148636,1e-8);
check(atOne.max_complex_error>r.pairs[0].max_complex_error);
near(atOne.slowest_decay,Math.max(...r.evanescent.map(v=>v.decay_per_step)));
const full=guide2d({...input,index_grid:[p,q,p,p,q,p]});
near(atOne.full_S[1][0][0],full.right.modes[0].forward[0]);
near(atOne.full_S[1][0][1],full.right.modes[0].forward[1]);

const wider={...input,index_grid:input.index_grid.map(row=>[1,...row,1])};
const expanded=guidebox(wider);
check(expanded.channels.length===4 && expanded.reciprocal && expanded.unitary);
check(expanded.basis[1].kind==='box_radiation');
const single=guide2d(wider);
near(expanded.summaries[0].guided,single.guided_R+single.guided_T);
near(expanded.summaries[0].box_radiation,
  single.right.residual_net_W_m-single.left.residual_net_W_m);
check(expanded.pairs.at(-1).complex_errors[2][0]<1e-5);

// Uniform box analytic sine modes with zero field at the two outer faces.
// All channels are below the cladding light line, including the first.
for (const polarization of ['TE','TM']) {
  const flat=Array(12).fill(1.5);
  const box=guidebox({...input,polarization,index_grid:[flat,flat,flat],gap_steps:[0,3]});
  const k=2*Math.PI/1000;
  const count=box.channels.length/2;
  check(count===3 && box.unitary && box.reciprocal);
  for (let j=0;j<count;j++) {
    const phi=Math.acos(1-((1.5*k*50)**2-4*0.25*Math.sin((j+1)*Math.PI/24)**2)/2);
    const m=box.basis[j];
    near(m.phase_step_rad,phi);
    near(box.S[count+j][j][0],Math.cos(2*phi));
    near(box.S[count+j][j][1],Math.sin(2*phi));
    const metric=polarization==='TE'?1/376.730313668:376.730313668/(1.5**2);
    near(m.primary.reduce((s,x)=>s+x*x,0)*100e-9*metric*Math.sin(phi)/(2*k*50),1);
    for (const pair of box.pairs) near(pair.max_complex_error,0);
  }
}
for (const bad of [{gap_steps:[-1]},{gap_steps:[1,1]},{index_grid:[p,q]}]) {
  let failed=false;
  try {guidebox({...input,...bad});} catch {failed=true;}
  check(failed);
}
