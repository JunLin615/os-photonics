'use strict';
const modalport=require('../os_photonics/modalport.cjs');
const fdfdmode=require('../os_photonics/fdfdmode.cjs');
function check(v) { if (!v) throw Error('unexpected port result'); }
function near(x,y,t=1e-11) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const input={wavelength_nm:1000,polarization:'TE',spacing_nm:100,
  index_profile:[1,1,2,2,1,1],z_nm:0,dz_nm:50,
  planes:[Array(6).fill([1,0]),Array(6).fill([0,1])]};
const result=modalport(input);

near(result.net_W_m,600e-9/(2*376.730313668*Math.PI/10),1e-22);
check(result.residual_norm_fraction>0 && result.residual_net_W_m>0);
near(result.balance_error_W_m,0,1e-22);

const root=Math.sqrt(3)/2;
for (const polarization of ['TE','TM']) {
  const spec={wavelength_nm:1550,spacing_nm:10,polarization,
    index_profile:[...Array(100).fill(1.45),...Array(22).fill(3.48),...Array(100).fill(1)]};
  const m=fdfdmode(spec).modes[0];
  // Choose beta*d=1. Longitudinal recurrence p[j+1]=p[j]-p[j-1]
  // has roots 1/2 ± i sqrt(3)/2. Launch a=1 and b=i/2 at z0.
  const d=1e9/m.beta_rad_m;
  const f=m.fields[polarization==='TE'?'E_V_m':'H_A_m'].map(([v])=>v);
  const plane=(x,y)=>f.map(v=>[x*v,y*v]);
  const sample={...spec,z_nm:20,dz_nm:d,reference_z_nm:20+d,
    planes:[plane(1,0.5),plane(0.5+root/2,root+0.25)]};
  const r=modalport(sample), p=r.modes[0];
  near(p.phase_step_rad,Math.PI/3);
  near(p.condition_number,Math.sqrt(3));
  near(p.forward[0],0.5*Math.sqrt(root));
  near(p.forward[1],root*Math.sqrt(root));
  near(p.backward[0],root/2*Math.sqrt(root));
  near(p.backward[1],0.25*Math.sqrt(root));
  near(r.forward_W_m,root);
  near(r.backward_W_m,root/4);
  near(r.net_W_m,0.75*root);
  near(r.balance_error_W_m,0);
  check(r.residual_norm_fraction<1e-25);
  const standing=modalport({...sample,planes:[plane(2,0),plane(1,0)]});
  near(standing.net_W_m,0);
  near(standing.backward_W_m,root);
  near(standing.forward_W_m,root);
  const reverse=modalport({...sample,planes:sample.planes.slice().reverse()});
  near(reverse.net_W_m,-r.net_W_m);
  near(reverse.forward_W_m,r.backward_W_m);
  for (const [step,status] of [[2.01*d,'unresolved_dispersion'],[1e-10*d,'ill_conditioned']]) {
    const rejected=modalport({...sample,dz_nm:step});
    check(rejected.modes[0].status===status && rejected.resolved_count===0);
    near(rejected.residual_norm_fraction,1);
    near(rejected.net_W_m,rejected.residual_net_W_m,1e-8);
  }
}

// A uniform-box odd transverse sine above the propagation cutoff.
// The real decaying branch has zero flux but a nonzero unprojected field.
const nx=10, h=50, d=40;
const u=2+(d/h)**2*(4*Math.sin(Math.PI/nx)**2-(2*Math.PI*h/1000)**2);
const decay=(u-Math.sqrt(u*u-4))/2;
const sine=Array.from({length:nx},(_,i)=>Math.sin(2*Math.PI*(i+0.5)/nx));
const tail=modalport({...input,index_profile:Array(nx).fill(1),spacing_nm:h,dz_nm:d,
  planes:[1,decay].map(c=>sine.map(v=>[c*v,0]))});
check(tail.resolved_count===0 && tail.residual_norm_fraction===1);
near(tail.residual_net_W_m,0);
for (const invalid of [{dz_nm:0},{planes:[[]]},{reference_z_nm:NaN},{condition_limit:0}]) {
  let failed=false;
  try {modalport({...input,...invalid});} catch {failed=true;}
  check(failed);
}

// An unrequested guided order belongs to the residual, even if it
// transports power. The TM weight is essential to keep orders orthogonal.
const stack={polarization:'TM',wavelength_nm:1550,spacing_nm:10,count:2,
  index_profile:[...Array(100).fill(1.45),...Array(70).fill(3.48),...Array(100).fill(1)]};
const [fundamental,excited]=fdfdmode(stack).modes;
const sample={...stack,z_nm:0,dz_nm:1e9/excited.beta_rad_m,
  planes:[[1,0],[0.5,root]].map(([x,y])=>excited.fields.H_A_m.map(([v])=>[v*x,v*y]))};
const partial=modalport({...sample,count:1}), full=modalport(sample);
near(partial.residual_net_W_m,root);
near(partial.forward_W_m,0);
near(full.residual_net_W_m,0);
near(full.forward_W_m,root);
check(fundamental.n_eff>excited.n_eff);
