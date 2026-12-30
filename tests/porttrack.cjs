'use strict';
const vectorchannel=require('../os_photonics/vectorchannel.cjs');
const porttrack=require('../os_photonics/porttrack.cjs');
function sample(wavelength_nm) {
  const r=vectorchannel({wavelength_nm,spacing_nm:250,count:2,
    index_grid:Array.from({length:3},()=>Array(4).fill(1.5))});
  return {wavelength_nm,spacing_nm:250,source:'synthetic PEC',channels:['a','b'],
    port_ids:['end','end'],reference_planes_nm:[0,0],
    modes:r.modes.map(m=>({...m,relative_error:0.01,n_eff_error:0.001}))};
}
const reference=sample(1000),target=sample(1010);
target.modes.reverse();
target.S=[[[0,1],[0,0]],[[0,0],[1,0]]];
const r=porttrack({reference,target,error_source:'synthetic norm and index bounds'});

function check(ok) { if (!ok) throw Error('unexpected port assignment'); }
function near(a,b,t=1e-9) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const error_source='synthetic deterministic bounds';
check(r.status==='matched'&&r.matches[0].target_index===1&&r.matches[0].margin_lower>1.99);
near(r.S[0][0][0],1);near(r.S[1][1][1],1);
// Independent discrete PEC TE10 dispersion.
near(reference.modes[0].n_eff,Math.sqrt(1.5**2-(1000*Math.sin(Math.PI/8)/(250*Math.PI))**2));

function rotate(z,t) {
  return [z[0]*Math.cos(t)-z[1]*Math.sin(t),z[1]*Math.cos(t)+z[0]*Math.sin(t)];
}
function phase(m,t) {
  return {...m,fields:Object.fromEntries(Object.entries(m.fields).map(([name,g])=>
    [name,g.map(row=>row.map(z=>rotate(z,t)))]))};
}
// A reciprocal unitary splitter in time-reversed power bases.
// Apply two unrelated phase conventions and reverse the channel order.
const th=[0.52,-1.14],q=Math.SQRT1_2,S=[[[q,0],[0,q]],[[0,q],[q,0]]];
const trial={...target,modes:target.modes.map((m,j)=>phase(m,th[j])),
  S:th.map((x,i)=>th.map((y,j)=>rotate(S[1-i][1-j],x+y)))};
const aligned=porttrack({reference,target:trial,error_source});
for (let i=0;i<2;i++) for (let j=0;j<2;j++) for (let k=0;k<2;k++)
  near(aligned.S[i][j][k],S[i][j][k]);
const shifted=porttrack({reference,target:{...trial,
  modes:trial.modes.map(m=>phase(m,0.009))},error_source});
for (let i=0;i<2;i++) for (let j=0;j<2;j++) {
  const change=Math.hypot(...S[i][j].map((x,k)=>x-shifted.S[i][j][k]));
  check(change>0.01&&change<=aligned.phase_only_error[i][j]);
}

// Synthetic equal-impedance transverse patterns on an edge grid.
// Both complete pairs have unit flux and remain orthogonal under rotation.
function basis(degrees,e=0,d=0) {
  const modes=[0,1].map(i=>{
    const t=degrees*Math.PI/180+i*Math.PI/2,X=[Math.cos(t),0],Y=[Math.sin(t),0],H=[-Y[0],0];
    return {n_eff:1.5-i*0.01,n_eff_error:d,relative_error:e,
      fields:{Ex_V_m:[[X],[X]],Hy_A_m:[[X],[X]],Ey_V_m:[[Y,Y]],Hx_A_m:[[H,H]]}};
  });
  return {...reference,source:'synthetic rotations',spacing_nm:1e9,modes,S};
}
const match=(d,e=0,index=0)=>porttrack({reference:basis(0),target:basis(d,e,index),min_overlap:0.3,error_source});
check(match(40).matches[0].target_index===0&&match(46).matches[0].target_index===1);
// A six-degree perturbation of the target can reverse the optimal pairing.
const uncertain=match(40,2*Math.sin(Math.PI/60));
check(uncertain.matches[0].status==='assignment_unresolved'&&uncertain.S===null);
const [a,b]=uncertain.overlaps[0];
check(a.min<=match(46).overlaps[0][0].nominal&&b.max>=match(46).overlaps[0][1].nominal);
check(match(0,0,0.006).matches[0].status==='index_cluster');
const clustered=porttrack({reference,target:{...target,
  modes:target.modes.map(m=>({...m,n_eff_error:0.04}))},error_source});
check(clustered.status==='unresolved'&&clustered.S===null);
// Distinct physical ports cannot exchange even for close indices.
const separated=basis(0,0,0.01);
separated.port_ids=['left','right'];
check(porttrack({reference:separated,target:separated,error_source}).status==='matched');
for (const bad of [{...target,reference_planes_nm:[0,1]}, {...target,spacing_nm:200},
    {...target,modes:[target.modes[0],target.modes[0]]},
    {...target,modes:target.modes.map(m=>({...m,relative_error:1}))},
    {...target,port_ids:['other','other']},{...target,S:[[0]]}]) {
  let failed=false;
  try {porttrack({reference,target:bad,error_source});} catch {failed=true;}
  check(failed);
}

// Fixed launch into the reciprocal splitter. At port a the waves
// cancel exactly at nominal phase. If each input moves by <=d, the
// largest dark power is 2 sin²(d), while total power stays at 2 W.
const launch={source:'synthetic quadrature inputs',incident:[[1,0],[0,1]]};
const split={reference:basis(0),target:basis(0,0.2),error_source};
const dark=porttrack({...split,coherent:{...launch,receive_channels:['a']}}).coherent;
near(dark.nominal_W,0);
near(dark.interval_W[0],0);
near(dark.interval_W[1],2*0.2**2);
const total=porttrack({...split,coherent:launch}).coherent;
near(total.interval_W[0],2);near(total.interval_W[1],2);
// A common output rephasing never affects collected power.
const only=porttrack({...split,coherent:{...launch,incident:[[0,0],[0,1]],
  receive_channels:['a']}}).coherent;
near(only.interval_W[0],0.5);near(only.interval_W[1],0.5);
const bright=porttrack({...split,coherent:{...launch,incident:[[1,0],rotate([0,-1],0.1)],
  receive_channels:['a']}}).coherent;
near(bright.interval_W[1],2);
check(bright.nominal_W<1.999&&bright.maximum.phase_rad.every(x=>Math.abs(x)<0.1));

// Three equal phasors into a unitary Fourier combiner. For d<pi/4
// the sum of pair cosines is concave throughout this cube, so a
// minimum occurs at a corner with one phase opposite the other two.
const triple=Array.from({length:3},(_,i)=>'p'+i);
function tri(e) {
  const seed=basis(0,e);
  return {...seed,channels:triple,port_ids:triple,reference_planes_nm:[0,0,0],
    modes:triple.map(()=>seed.modes[0]),
    S:triple.map((_,i)=>triple.map((_,j)=>rotate([1/Math.sqrt(3),0],2*Math.PI*i*j/3)))};
}
const coherent={source:'synthetic coherent',incident:triple.map(()=>[1,0]),receive_channels:['p0']};
const model={reference:tri(0),target:tri(0.3),error_source,coherent};
const result=porttrack(model).coherent;
const exact=3-8*0.3**2/3;
near(result.minimum.power_W,exact);
near(result.maximum.power_W,3);
check(result.status==='bounded'&&result.interval_W[0]<=exact+1e-12&&
  exact-result.interval_W[0]<=result.tolerance_W&&result.interval_W[1]>=3-1e-12);
const coarse=porttrack({...model,coherent:{...coherent,max_boxes:1}}).coherent;
check(coarse.status==='budget_limit'&&coarse.interval_W[0]<exact-0.1);
for (const witness of [result.minimum,result.maximum]) {
  const v=witness.phase_rad.map(t=>rotate([1/Math.sqrt(3),0],t));
  near(v.reduce((s,z)=>s+z[0],0)**2+v.reduce((s,z)=>s+z[1],0)**2,witness.power_W);
  check(witness.phase_rad.every(x=>Math.abs(x)<=Math.asin(0.3)+1e-12));
}
const uncertainLaunch=porttrack({...split,target:basis(45),coherent:launch});
check(uncertainLaunch.coherent.interval_W===null);
for (const bad of [{receive_channels:['a','a']},{receive_channels:['other']},
    {incident:[[1,0]]},{source:''},{max_boxes:0},{tolerance_W:0}]) {
  let failed=false;
  try {porttrack({...split,coherent:{...launch,...bad}});} catch {failed=true;}
  check(failed);
}
