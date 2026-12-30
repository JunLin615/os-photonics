"use strict";
const solve=require("../os_photonics/mueller.cjs");
const base={source:"generated",instrument:"ideal",specimen:"sample",kind:"synthetic"};
const run=observations=>solve({...base,observations});
const states=[[1,0,0,0],[1,1,0,0],[1,0,1,0],[1,0,0,1]];
function rows(powers) {
  return states.flatMap((incident_W,i)=>states.map((state,j)=>({
    incident_W,response:state.map(x=>x/2),id:i+"-"+j,
    power_W:powers[i][j],sigma_W:0.01,split:"fit"
  })));
}
function near(x,y) {
  if (!Number.isFinite(x)||Math.abs(x-y)>1e-11) throw Error(x+" != "+y);
}
function check(ok) { if (!ok) throw Error("Mueller test failed"); }
function fails(data) {
  try { run(data); } catch { return; }
  throw Error("accepted invalid data");
}
const uniform=rows(states.map(()=>states.map(()=>0.25)));
const depol=run(uniform);
near(depol.matrix[0][0],0.5);
near(depol.depolarization_index,0);
depol.coherency_eigenvalues.forEach(x=>near(x,0.125));
check(depol.status==="physical"&&depol.holdout_chi2===null);
// M00 is twice one reading. M33 is twice a difference of differences.
near(depol.sigma_matrix[0][0],0.02);
near(depol.sigma_matrix[3][3],0.04);

// Repeat the direct M00 reading at twice the uncertainty.
const repeated=run([...uniform,{...uniform[0],id:"repeat",power_W:.3,sigma_W:.02}]);
near(repeated.matrix[0][0],.52);
near(repeated.fit_chi2,5);
near(repeated.sigma_matrix[0][0],2/Math.sqrt(12500));

// Jones diag(1,i) gives Cxy'=-i Cxy, hence U'=V, V'=-U.
const plate=rows([[.5,.5,.5,.5],[.5,1,.5,.5],[.5,.5,.5,0],[.5,.5,1,.5]]);
const blind={...plate[0],id:"blind",split:"holdout",incident_W:[1,0,0,-1],
  response:[.5,0,-.5,0],power_W:.97};
const out=run([...plate,blind]);
check(out.status==="physical"&&out.rank===16);
near(out.matrix[2][3],1);
near(out.matrix[3][2],-1);
near(out.holdout_chi2,9);
near(out.fit_chi2,0);
near(out.depolarization_index,1);
out.coherency_eigenvalues.forEach((x,i)=>near(x,i===0?1:0));

// Complex conjugation preserves every Stokes length but fails complete positivity.
const conjugate=run(rows([[.5,.5,.5,.5],[.5,1,.5,.5],[.5,.5,1,.5],[.5,.5,.5,0]]));
check(conjugate.passive&&!conjugate.completely_positive&&conjugate.status==="nonphysical");
near(conjugate.matrix[3][3],-1);
near(conjugate.coherency_eigenvalues[3],-.5);
const gain=run(uniform.map(r=>({...r,power_W:.75})));
check(gain.completely_positive&&!gain.passive&&gain.status==="nonphysical");
near(gain.max_gain,1.5);
const partial=run([...plate.slice(0,15),{...plate[15],split:"holdout"}]);
check(partial.rank===15&&partial.matrix===null&&partial.status==="rank_deficient");
fails([...plate,{...plate[0],split:"holdout"}]);
fails([{...blind,split:"fit",incident_W:[1,1,1,0]}]);
fails([{...blind,split:"fit",sigma_W:0}]);

// Each normalized M12 limit is tangent to the two-reading disk.
// (.25*t)^2 = (.01)^2 * (1+(1+t)^2).
const bounded=(observations,fit_radius)=>solve({...base,observations,fit_radius}).normalized;
const box=bounded(uniform,1);
near(box.gain[0],.48);
near(box.gain[1],.52);
const edges=box.intervals[0][1];
check(edges[0]<0&&edges[1]>0);
for(const t of edges)near(625*t*t,1+(1+t)**2);
near(box.intervals[0][0][0],1);
near(box.intervals[0][0][1],1);
check(bounded(uniform,26).status==="unresolved");
const conflict=[...uniform,{...uniform[0],id:"new",power_W:.29}];
check(bounded(conflict,2).status==="incompatible");
near(bounded(conflict,3).minimum,Math.sqrt(8));
near(bounded(conflict,3).gain[0],.54-.02/Math.sqrt(2));
near(bounded([...uniform,blind],1).matrix_error,box.matrix_error);

// Each observation is explainable alone. The same direct reading
// cannot move up and down at once. Identical positive deviations instead
// have their optimum on the fit budget boundary.
function joint(offsets){
  const held=offsets.map((v,i)=>({...uniform[0],id:"held"+i,split:"holdout",power_W:.25+v*.01}));
  const out=solve({...base,observations:[...uniform,...held],fit_radius:1});
  near(out.matrix[0][0],.5);
  const [a,b]=out.holdout_test.minimum;
  check(b-a<1e-8);
  return [a,b,out.holdout_test.witness[0][0]];
}
check(joint([.8])[1]<1e-8&&joint([-.8])[1]<1e-8);
for(const [data,d,m] of [[[.8,-.8],Math.sqrt(1.28),.5],[[2,2],Math.sqrt(2),.52]]){
  const [lo,hi,w]=joint(data);
  check(lo<=d&&d<=hi&&Math.abs(w-m)<1e-9);
}

const classify=(observations,fit_radius)=>solve({...base,observations,fit_radius}).physical_budget;
const tooBright=uniform.map(r=>({...r,power_W:.75}));
const bright=classify(tooBright,24);
check(bright.status==="excluded"&&bright.minimum[0]>24.999);
check(classify(tooBright,101).status==="witness");
check(classify(uniform,1).status==="witness");
const anti=rows([[.5,.5,.5,.5],[.5,1,.5,.5],[.5,.5,1,.5],[.5,.5,.5,0]]);
const bound=classify(anti,1);
check(bound.reason==="coherency"&&bound.status==="excluded");
check(classify(anti,bound.trial_radius+.1).status==="witness");

function refineFit(observations,fit_radius,physical_steps=128) {
  return solve({...base,observations,fit_radius,physical_steps}).physical_budget;
}
// Four unpolarized analyzer readings cannot exceed .5 W. A channel
// returning (1,.5,.5,.5) for every generator attains that lower bound.
const exactFit=refineFit(tooBright,48);
check(exactFit.minimum[0]<=50&&exactFit.minimum[1]>=50&&exactFit.minimum[0]>49.99);
check(exactFit.status==="excluded");
check(classify(anti,41).status==="unresolved");
check(refineFit(anti,41).status==="excluded");
const accepted=refineFit(anti,44);
check(accepted.status==="witness"&&accepted.minimum[1]-accepted.minimum[0]<.2);
const fitWithBlind=refineFit([...anti,blind],44);
near(fitWithBlind.trial_radius,accepted.trial_radius);
