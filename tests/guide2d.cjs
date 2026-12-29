'use strict';
const guide2d=require('../os_photonics/guide2d.cjs');
function check(ok) { if (!ok) throw Error('unexpected scattering'); }
function near(x,y,t=1e-10) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const p=[1,1,1,2,2,1,1,1];
const input={wavelength_nm:1000,polarization:'TE',spacing_nm:100,dz_nm:50,index_grid:[p,p,p,p]};
const r=guide2d(input);

near(r.T,1);
near(r.R,0);
const theta=r.left.modes[0].phase_step_rad;
near(r.right.modes[0].forward[0],Math.cos(3*theta));
near(r.right.modes[0].forward[1],Math.sin(3*theta));

// TE: adding the same permittivity shift at every x changes the
// separated longitudinal recurrence at one site by V=(kd)^2*delta.
// At that site r=-V/(V+2i sin theta), t=1+r.
const delta=1.5, V=(2*Math.PI*input.dz_nm/input.wavelength_nm)**2*delta;
const shifted=p.map(n=>Math.sqrt(n*n+delta));
const slab=guide2d({...input,index_grid:[p,shifted,p]});
const s=2*Math.sin(theta), re=-V*V/(V*V+s*s), im=V*s/(V*V+s*s);
near(slab.R,-re);
near(slab.T,1+re);
near(slab.left.modes[0].backward[0],re*Math.cos(2*theta)-im*Math.sin(2*theta));
near(slab.left.modes[0].backward[1],re*Math.sin(2*theta)+im*Math.cos(2*theta));

for (const polarization of ['TE','TM']) {
  const a=Array.from({length:20},(_,i)=>Math.abs(i-9.5)<2 ? 2.1 : 1.3);
  const b=a.slice();
  b[12]=2.6;
  const conf={polarization,wavelength_nm:1000,spacing_nm:80,dz_nm:45,
    index_grid:[a,a,b,b,a,a,a]};
  const left=guide2d(conf), right=guide2d({...conf,side:'right'});
  check(left.left.spectrum.evanescent>0 && left.left.spectrum.propagating>1);
  check(left.guided_R+left.guided_T<0.995 && left.T>left.guided_T);
  near(left.balance_error,0);
  near(right.balance_error,0);
  check(left.relative_residual<1e-12 && right.relative_residual<1e-12);
  near(left.left.modes[0].forward[0],1);
  near(right.right.modes[0].backward[0],1);
  for (let i=0;i<2;++i) near(left.right.modes[0].forward[i],right.left.modes[0].backward[i]);
  // Moving lead planes through uniform cells leaves all powers unchanged.
  const extended=guide2d({...conf,index_grid:[a,a,...conf.index_grid,a]});
  near(extended.R,left.R);
  near(extended.guided_T,left.guided_T);
  const other=a.map(v=>v>1.3 ? 2.3 : v);
  const junction={...conf,index_grid:[a,b,other,other]};
  const up=guide2d(junction), down=guide2d({...junction,side:'right'});
  near(up.balance_error,0);
  near(down.balance_error,0);
  for (let i=0;i<2;++i) near(up.right.modes[0].forward[i],down.left.modes[0].backward[i]);
  const flat=guide2d({...conf,index_grid:[a,a]});
  near(flat.guided_T,1);
  near(flat.guided_R,0);
}
for (const bad of [{index_grid:[p]},{index_grid:[p,[1,1,1]]},
    {dz_nm:500},{side:'up'},{order:3}]) {
  let failed=false;
  try {guide2d({...input,...bad});} catch {failed=true;}
  check(failed);
}
