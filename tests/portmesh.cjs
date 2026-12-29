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

// Half a TE10 trace. The central nodal control volume is split evenly.
// Direct modal fields E_y=F, -H_x=Y F on the unknown half have
// kernel norm squared (eta+1/eta)/4 for eta=Z0 Y.
const Z=376.730313668,eta=Y(6)*Z,K=(eta+1/eta)/4;
const val=i=>2*Math.sin(Math.PI*i/6)/(250e-9*Math.sqrt(6*4*Y(6)));
function half(right,dual=false,magnetic=true) {
  const j=right?3:0;
  return {Ex_V_m:grid(3,5,z),Hy_A_m:grid(3,5,z),
    Ey_V_m:grid(4,4,i=>[val(i+j)*(dual?eta:1),0]),
    Hx_A_m:grid(4,4,i=>[-val(i+j)*(dual?1/Z:Y(6))*Number(magnetic),0])};
}
const left={...guide(2),field_spacing_nm:250,source:'synthetic half TE10',
  fields:half(false),coverage:{center_nm:[-375,0],exterior_norm_limit_W:K,source:'analytic kernel'}};
const halfPort=portmesh(left);
const info=halfPort.coverage;
check(info.status==='conditional');
near(halfPort.before.net_W,0.5);
near(halfPort.launch.modes[0].forward[0],0.5);
near(info.measured_fraction,0.5);
near(info.sensitivity_gram[0][0],K);
near(info.per_mode[0].radius_sqrt_W,K);
near(info.forward_W[1],(0.5+K)**2);
near(info.backward_W[1],K*K);
near(halfPort.mesh_balance_error_W,0);
const right={...left,fields:half(true,true),coverage:{center_nm:[375,0]}};
const dual=portmesh(right);
check(dual.coverage.status==='missing_exterior_limit'&&dual.coverage.forward_W===undefined);
near((dual.before.E2_V2/Z+Z*dual.before.H2_A2)/4,K);
near(dual.launch.modes[0].forward[0],K);
near((dual.launch.modes[0].forward[0]+halfPort.launch.modes[0].forward[0])**2,info.forward_W[1]);
// An unmeasured standing trace has zero net flux and finite projections.
const standing=portmesh({...right,fields:half(true,true,false)});
near(standing.before.net_W,0);
check(standing.launch.forward_W>0.02);
near(standing.launch.forward_W,standing.launch.backward_W);

// Noncommensurate offset and pitch. Both staggered families cover
// the same window. A uniform trace gives the geometric area ratio.
const strange=portmesh({...left,count:2,field_spacing_nm:137,
  fields:{Ex_V_m:grid(3,5,()=>[a,0]),Hy_A_m:grid(3,5,()=>[a,0]),
    Ey_V_m:grid(4,4,()=>[a,0]),Hx_A_m:grid(4,4,()=>[-a,0])},
  coverage:{center_nm:[-210,60],source:'synthetic zero exterior',exterior_norm_limit_W:0}});
const covered=3*4*137**2/(1500*1000);
near(strange.coverage.measured_fraction,covered);
near(strange.before.net_W,2*covered);
near(strange.total_balance_error_W,0);
near(strange.coverage.forward_W[0],strange.launch.forward_W);
near(strange.coverage.forward_W[1],strange.launch.forward_W);
const complete=portmesh({...input,coverage:{center_nm:[0,0]}});
check(complete.coverage.status==='complete');
near(complete.coverage.forward_W[0],r.launch.forward_W);
for (const bad of [{center_nm:[-376,0]},{center_nm:[0,0],exterior_norm_limit_W:1},
    {...left.coverage,exterior_norm_limit_W:-1},null]) {
  let failed=false;
  try {portmesh({...left,coverage:bad});} catch {failed=true;}
  check(failed);
}

// One exterior field shared by both modes and directions. Reassemble
// orthogonal left/right strips on the complete target mesh independently.
const fill={Ex_V_m:grid(3,5,(i,j)=>[a*i/2,a*j/4]),Ey_V_m:grid(4,4,()=>[a/2,a]),
  Hx_A_m:grid(4,4,()=>[-a/Z,0]),Hy_A_m:grid(3,5,(i,j)=>[a*j/(4*Z),0])};
const missing=portmesh({...right,fields:fill,count:2});
const B0=(missing.before.E2_V2/Z+Z*missing.before.H2_A2)/4;
const known=portmesh({...left,count:2,coverage:{...left.coverage,exterior_norm_limit_W:B0}});
const addFields={};
for (const [key,rows] of Object.entries(known.fields))
  addFields[key]=rows.map((row,j)=>row.map((z,i)=>z.map((x,l)=>x+missing.fields[key][j][i][l])));
const assembled=portmesh({...left,fields:addFields,count:2,coverage:undefined});
for (const key of ['forward','backward']) {
  const [lo,hi]=known.coverage[key+'_W'];
  check(assembled.launch[key+'_W']>=lo&&assembled.launch[key+'_W']<=hi);
  known.coverage.per_mode.forEach((m,k)=>{
    const distance=Math.hypot(...m[key].map((x,j)=>x-assembled.launch.modes[k][key][j]));
    check(distance<=m.radius_sqrt_W+1e-10);
  });
}

// A one-pitch strip crossing the central antinode. In TE10 the strip
// sees relative electric samples 1/2, 1, sqrt(3)/2 at x=-500,0,250.
// The maximum lies strictly inside the allowed translation interval.
const strip={...left,source:'synthetic strip',
  fields:{Ex_V_m:grid(1,5,z),Hy_A_m:grid(1,5,z),
    Ey_V_m:grid(2,4,()=>[1e7,0]),Hx_A_m:grid(2,4,()=>[-4e4,0])},
  coverage:{center_nm:[-125,0],center_error_nm:[375,0],
    exterior_norm_limit_W:0.001,source:'synthetic budget'}};
const window=portmesh(strip).coverage,reg=window.registration;
const peak=reg.forward.max_measured_W[0];
const amp=250e-9*1000e-9*val(3)*(1e7*Y(6)+4e4)/4;
near(peak.value,amp**2);
near(peak.center_nm[0],0);
near(reg.forward.max_change_sqrt_W[0].value,amp*Math.sqrt(3)/4);
near(reg.max_diagonal[0].value,2*K*(1-1/12));
near(window.forward_W[1],(amp+Math.sqrt(0.001*2*K*(1-1/12)))**2);
for (const [x,ratio] of [[-500,1/4],[250,3/4]]) {
  const v=portmesh({...strip,coverage:{center_nm:[x,0]}});
  near(v.launch.forward_W,peak.value*ratio);
}
const unbounded=portmesh({...strip,coverage:{...strip.coverage,exterior_norm_limit_W:undefined}}).coverage;
check(unbounded.status==='missing_exterior_limit'&&unbounded.forward_W===undefined);
near(unbounded.registration.forward.max_measured_W[0].value,amp**2);

// Offset, complex, two-mode fields and partial node supports in both
// axes. Independent fixed placements check the directional bounds.
const scan={...strip,count:2,fields:fill,field_spacing_nm:137,
  coverage:{...strip.coverage,center_nm:[-210,60],center_error_nm:[150,120]}};
const swept=portmesh(scan).coverage;
for (const center_nm of [[-357,-53],[-169.5,93.1],[-77,178]]) {
  const fixed=portmesh({...scan,coverage:{...scan.coverage,center_nm,center_error_nm:undefined}});
  for (const name of ['forward','backward']) {
    const key=name+'_W';
    check(fixed.launch[key]<=swept.registration[name].max_joint_measured_W.value+1e-12);
    check(fixed.coverage[key][0]>=swept[key][0]-1e-12&&fixed.coverage[key][1]<=swept[key][1]+1e-12);
    for (const [j,m] of fixed.launch.modes.entries()) {
      const nominal=swept.per_mode[j][name];
      check(Math.hypot(...m[name].map((x,k)=>x-nominal[k]))<=
        swept.registration[name].max_change_sqrt_W[j].value+1e-12);
    }
  }
}
for (const center_error_nm of [[501,0],[0,1],[-1,0],null]) {
  let failed=false;
  try {portmesh({...strip,coverage:{...strip.coverage,center_error_nm}});} catch {failed=true;}
  check(failed);
}

// Whole receiver, but 500 nm sample pitch versus 250 nm receiver pitch.
// Each Ey/Hx sample is one value even where several target supports
// intersect. The adjoint averages of sin(pi*x/1500) follow from geometry.
const avg=[0.25,0.375+Math.sqrt(3)/4,0.375+Math.sqrt(3)/4,0.25];
const sampledK=2*K*(500*avg[0]**2+1000*avg[1]**2)/750;
const empty={Ex_V_m:grid(3,3,z),Hy_A_m:grid(3,3,z),
  Ey_V_m:grid(4,2,z),Hx_A_m:grid(4,2,z)};
const measurement_error={norm_limit_W:sampledK,source:'synthetic complex error ball'};
const noisy={...left,field_spacing_nm:500,fields:empty,
  coverage:{center_nm:[0,0],measurement_error}};
const measured=portmesh(noisy).coverage;
near(measured.measurement_error.per_mode_radius_sqrt_W[0],sampledK);
near(measured.forward_W[1],sampledK**2);
check(sampledK<2*K*0.95);
// Purely imaginary adversary saturates the disk, checking the original
// sample areas and both impedance factors independently.
const eScale=val(3);
const adversary={...empty,Ey_V_m:grid(4,2,i=>[0,eta*eScale*avg[i]]),
  Hx_A_m:grid(4,2,i=>[0,-eScale*avg[i]/Z])};
const realized=portmesh({...noisy,fields:adversary,coverage:undefined});
near((realized.before.E2_V2/Z+Z*realized.before.H2_A2)/4,sampledK);
near(realized.launch.modes[0].forward[1],sampledK);
near(realized.launch.forward_W,measured.forward_W[1]);

// Independent synthetic sources, no statistical independence assumed.
// Sensitivity peaks inside the registration range at the antinode.
const combined={...strip.coverage,source:undefined,registration_source:'stage',
  exterior_source:'exterior',measurement_error:{...measurement_error,norm_limit_W:0.001}};
const combinedResult=portmesh({...strip,coverage:combined}).coverage;
const err=combinedResult.measurement_error;
near(err.max_diagonal[0].value,2*K/3);
near(err.max_diagonal[0].center_nm[0],0);
check(combinedResult.exterior_source==='exterior'&&combinedResult.registration_source==='stage'
  &&err.source===measurement_error.source);
near(combinedResult.forward_W[1],(Math.sqrt(window.forward_W[1])+Math.sqrt(0.001*2*K/3))**2);
const unknown=portmesh({...strip,coverage:{...combined,exterior_norm_limit_W:undefined}}).coverage;
check(unknown.status==='missing_exterior_limit'&&!unknown.forward_W);
near(unknown.measurement_error.joint_radius_sqrt_W,Math.sqrt(0.001*2*K/3));
const zeroError=portmesh({...strip,coverage:{...combined,
  measurement_error:{...measurement_error,norm_limit_W:0}}}).coverage;
near(zeroError.forward_W[1],window.forward_W[1]);
const two=portmesh({...scan,coverage:{...scan.coverage,measurement_error}}).coverage;
const fixedError=portmesh({...scan,coverage:{...scan.coverage,measurement_error,
  center_nm:[-170,91],center_error_nm:undefined}}).coverage;
check(two.measurement_error.max_trace.value>=fixedError.measurement_error.max_trace.value);
check(two.forward_W[1]>=fixedError.forward_W[1]);
for (const bad of [null,{norm_limit_W:-1,source:'invalid'},{norm_limit_W:1},{source:'missing bound'}]) {
  let failed=false;
  try {portmesh({...noisy,coverage:{...noisy.coverage,measurement_error:bad}});} catch {failed=true;}
  check(failed);
}
