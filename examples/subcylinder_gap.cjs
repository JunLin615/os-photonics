"use strict";
// Synthetic two-hypothesis power experiment. Run node examples/subcylinder_gap.cjs
const solve=require("../os_photonics/subcylinder.cjs");

function measure(gap_nm,radius_nm=60,focus_z_nm=0,order=12,panels=4) {
  const beam={illumination_na:.6,side:"upper",focus_z_nm,incident_W_per_m:.001};
  const input={task:"subcylinder",wavelength_nm:532,n:[1.5,.02],substrate_n:1.5,
    radius_nm,gap_nm,polarization:"TE",order,panels,rtol:1e-7};
  const core=solve({...input,beam:{...beam,na:.4}});
  const dark=solve({...input,beam:{...beam,inner_na:.6,na:1}});
  if ([core,dark].some(x=>x.status!=="computed")) throw Error("unresolved beam");
  const length_m=.001,scale=length_m*1e12;
  const diagnostic_pW=Math.max(core.diagnostics.metric,dark.diagnostics.metric)*
    scale*beam.incident_W_per_m;
  return {gap_nm,radius_nm,focus_z_nm,order,panels,diagnostic_pW,
    core_pW:core.accepted_W_per_m.total*scale,dark_pW:dark.accepted_W_per_m.total*scale,
    all_upper_pW:core.upper.total*scale*beam.incident_W_per_m,
    scattered_core_pW:core.accepted_W_per_m.scattered*scale,
    interference_core_pW:core.accepted_W_per_m.interference*scale,
    background_core_pW:core.accepted_W_per_m.background*scale};
}

// First common nonnegative floor f for which all channel reading intervals
// overlap. The two hypotheses may fit different common source scales.
// A feasible pair can always be scaled down until one scale hits min.
// On each such edge the required f is the maximum of affine functions.
function threshold(A,B,{relative=.02,min=.5,max=2}={}) {
  if (!(Array.isArray(A)&&A.length&&Array.isArray(B)&&B.length===A.length&&
      [...A,...B,min,max,relative].every(Number.isFinite)&&
      [...A,...B].every(x=>x>=0)&&min>0&&max>=min&&relative>=0&&relative<1))
    throw Error("invalid powers or uncertainties");
  let best={floor_pW:Infinity};
  for (const flip of [false,true]) {
    const [X,Y]=flip?[B,A]:[A,B];
    const lines=[[0,0]];
    X.forEach((x,i)=>{
      for (const sign of [-1,1]) lines.push([
        (sign-relative)*x*min/2,(-sign-relative)*Y[i]/2]);
    });
    const knots=[min,max];
    for (const [a,b] of lines) for (const [c,d] of lines) {
      if (b!==d) {
        const t=(c-a)/(b-d);
        if (t>min&&t<max) knots.push(t);
      }
    }
    for (const t of knots) {
      const floor_pW=Math.max(...lines.map(([a,b])=>a+b*t));
      if (floor_pW<best.floor_pW)
        best={floor_pW,scale20:flip?t:min,scale21:flip?min:t};
    }
  }
  // Explicit common readings at the ambiguity boundary.
  best.readings_pW=A.map((a,i)=>{
    const x=best.scale20*a,y=best.scale21*B[i],f=best.floor_pW;
    const low=Math.max(0,(Math.max(x,y)-f)/(1+relative));
    const high=(Math.min(x,y)+f)/(1-relative);
    if (low>high+1e-9) throw Error("failed overlap witness");
    return (low+high)/2;
  });
  return best;
}

function study() {
  const pair=(...args)=>[20,21].map(gap=>measure(gap,...args));
  const nominal=pair(),fine=pair(60,0,16,8);
  const radii=[pair(59),nominal,pair(61)];
  const focus=[pair(60,-10),nominal,pair(60,10)];
  const channels=x=>[x.core_pW,x.dark_pW];
  const joint=(a,b)=>threshold(channels(a),channels(b));
  const fixed={min:1,max:1};
  const limits={};
  for (const key of ["all_upper_pW","core_pW","scattered_core_pW","dark_pW"])
    limits[key]=threshold(...nominal.map(x=>[x[key]]),fixed);
  function nuisance(pairs) {
    const trials=pairs.flatMap(([a])=>pairs.map(([,b])=>({
      radius_nm:[a.radius_nm,b.radius_nm],focus_z_nm:[a.focus_z_nm,b.focus_z_nm],
      ...joint(a,b)})));
    return trials.sort((a,b)=>a.floor_pW-b.floor_pW)[0];
  }
  const shift_pW=Math.max(...nominal.flatMap((x,i)=>
    channels(x).map((v,j)=>Math.abs(v-channels(fine[i])[j]))));
  return {nominal,fine,shift_pW,limits,unknown_core:threshold(...nominal.map(x=>[x.core_pW])),
    unknown_joint:joint(...nominal),fine_joint:joint(...fine),
    radii:[radii[0],radii[2]],focus:[focus[0],focus[2]],
    unknown_radius:nuisance(radii),unknown_focus:nuisance(focus)};
}
module.exports={measure,threshold,study};
if (require.main===module) console.log(JSON.stringify(study(),null,2));
