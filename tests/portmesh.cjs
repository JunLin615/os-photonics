'use strict';
const vectorchannel=require('../os_photonics/vectorchannel.cjs');
const portmesh=require('../os_photonics/portmesh.cjs');
function guide(k) {
  return {wavelength_nm:1000,spacing_nm:500/k,
    index_grid:Array.from({length:2*k},()=>Array(3*k).fill(1.5))};
}
const fields=vectorchannel(guide(4)).modes[0].fields;
const input={...guide(3),source:'synthetic TE10',field_spacing_nm:125,fields};
const r=portmesh(input);

const check=ok=>{if (!ok) throw Error('unexpected mesh transfer');};
const near=(x,y,t=1e-9)=>{if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y);};
near(r.before.net_W,1);near(r.total_balance_error_W,0);
near(r.before.net_W-r.after.net_W,r.residual.net_W);
near(r.residual.net_W,r.residual.flux_bound_W);
check(r.launch.residual_net_W>0.0009&&r.residual.net_W>0.015);

// Independent TE10 discrete impedance and scalar overlap on a
// common 72-bin midpoint grid resolving all node supports exactly.
const Y=n=>Math.sqrt(1.5**2-(1000*n/(1500*Math.PI)*Math.sin(Math.PI/(2*n)))**2)/376.730313668;
const f=(n,x)=>Math.sin(Math.PI*Math.round(n*x)/n);
let C=0;
for (let i=0;i<72;i++) {
  const x=(i+0.5)/72;
  C+=2*f(12,x)*f(9,x)/72;
}
const ratio=Math.sqrt(Y(9)/Y(12)),F=C*(ratio+1/ratio)/2,B=C*(ratio-1/ratio)/2;
near(r.launch.modes[0].forward[0],F);
near(r.launch.modes[0].backward[0],B);
const other=vectorchannel(guide(3)).modes[0].fields;
const reverse=portmesh({...guide(4),source:input.source,field_spacing_nm:500/3,fields:other});
near(reverse.launch.modes[0].forward[0],F);
near(reverse.launch.modes[0].backward[0],-B);

// Equal grids are the identity. Complex standing-wave superposition
// preserves relative E/H signs, including the imaginary part.
const same=portmesh({...input,field_spacing_nm:500/3,fields:other});
near(same.launch.forward_W,1);near(same.unresolved_H_fraction,0);
const mixed={};
for (const [k,g] of Object.entries(fields)) {
  if (!['Ex_V_m','Ey_V_m','Hx_A_m','Hy_A_m'].includes(k)) continue;
  mixed[k]=g.map(row=>row.map(([x])=>[x,k[0]==='E'?x/2:-x/2]));
}
const m=portmesh({...input,fields:mixed});
near(m.before.net_W,0.75);
near(m.launch.modes[0].forward[1],B/2);
near(m.launch.modes[0].backward[1],F/2);
near(m.total_balance_error_W,0);

// Piecewise constant fine stripes cancel under a factor-two coarsening.
// Their full 1 W is in the overlay residual, not receiver modes.
const grid=(x,y,g)=>Array.from({length:y},(_,j)=>Array.from({length:x},(_,i)=>g(i,j)));
const a=Math.sqrt(2/(1500e-9*1000e-9));
const z=()=>[0,0],stripe=i=>[0,i%2?-a:a];
const patterns={Ex_V_m:grid(12,9,stripe),Hy_A_m:grid(12,9,stripe),
  Ey_V_m:grid(13,8,z),Hx_A_m:grid(13,8,z)};
const cancel=portmesh({...input,...guide(2),fields:patterns});
near(cancel.before.net_W,1);near(cancel.residual.net_W,1);
near(cancel.unresolved_E_fraction,1);near(cancel.launch.forward_W,0);
const dark=portmesh({...input,...guide(2),fields:{...patterns,Hy_A_m:grid(12,9,z)}});
near(dark.before.net_W,0);near(dark.unresolved_E_fraction,1);
check(dark.unresolved_H_fraction===null);

// Outer nodes carry half area. A constant two-polarization trace must
// stay constant even with irregular overlap fractions.
const constant=portmesh({...input,fields:{Ex_V_m:grid(12,9,()=>[a,0]),Hy_A_m:grid(12,9,()=>[a,0]),
  Ey_V_m:grid(13,8,()=>[a,0]),Hx_A_m:grid(13,8,()=>[-a,0])}});
near(constant.before.net_W,2);near(constant.after.net_W,2);
near(constant.fields.Ex_V_m[0][0][0]/a,1);near(constant.residual.flux_bound_W,0);
for (const bad of [{field_spacing_nm:120},{fields:{...fields,Hx_A_m:null}},{focus:{}},
    {fields:{...fields,Ey_V_m:fields.Ey_V_m.slice(1)}}]) {
  let failed=false;
  try {portmesh({...input,...bad});} catch {failed=true;}
  check(failed);
}
