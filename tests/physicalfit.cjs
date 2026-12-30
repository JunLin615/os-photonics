"use strict"
const fit=require("../os_photonics/physicalfit.cjs")
const cases=require("../os_photonics/examples.cjs")
const q=JSON.parse(JSON.stringify(cases.physicalfit))
const check=ok=>{if(!ok)throw Error("physical fit")}
const near=(a,b,e=1e-7)=>check(Math.abs(a-b)<e)
const r=fit(q)
check(r.original.status==="nonphysical"&&r.original.passive&&!r.original.completely_positive)
near(r.original.fit_chi2,0)
near(r.lower_chi2,16e4/27)
near(r.fit_chi2,r.lower_chi2)
near(r.holdout_chi2,0)
for(let i=0;i<4;i++)near(r.matrix[i][i],[1,1/3,1/3,-1/3][i])
q.observations[0].sigma_W=.006
const partial=fit({...q,max_steps:1}),full=fit(q)
check(partial.status==="budget"&&full.status==="bounded"&&full.steps>0)
check(partial.lower_chi2<=full.fit_chi2&&partial.fit_chi2>full.fit_chi2)
check(full.fit_chi2-full.lower_chi2<=.001&&full.physics.passive&&full.physics.completely_positive)
q.observations.at(-1).power_W=.9
const changed=fit(q)
near(changed.fit_chi2,full.fit_chi2)
check(changed.holdout_chi2>full.holdout_chi2)
check(fit({...q,observations:q.observations.slice(1)}).status==="rank_deficient")
const clean=fit(cases.mueller)
near(clean.fit_chi2,0)
near(clean.matrix[0][0],.5)
// Demand gain above one. Symmetric analyzer pairs cannot explain it
// with diattenuation. Optimum is unit gain with zero polarization.
for(const o of q.observations){o.sigma_W=.01;o.power_W=.55}
const gain=fit(q)
near(gain.fit_chi2,400)
near(gain.physics.max_gain,1)

// One unpolarized flux datum constrains mean gain but not diattenuation.
// At mean m<=.5 a passive polarizer can return any p power in [0,2m].
const only={id:"mean",split:"fit",incident_W:[1,0,0,0],response:[1,0,0,0],sigma_W:.01,power_W:.3};
function probe(s,y){
  const held={...only,id:"receiver",split:"holdout",incident_W:s,power_W:y};
  const data=fit({...q,observations:[only,held],fit_radius:1,predict_id:"receiver",max_steps:1500});
  check(data.status==="rank_deficient"&&data.original.rank===1&&!data.matrix);
  return data.prediction;
}
const p=probe([1,1,0,0],.45),unpolarized=probe([1,0,0,0],.30);
near(p.range_W[0],0,1e-6);near(p.range_W[1],.62,1e-6);
near(p.feasible_W[1],.62,1e-6);
near(unpolarized.range_W[0],.29,1e-6);near(unpolarized.range_W[1],.31,1e-6);
near(probe([1,1,0,0],0).range_W[1],p.range_W[1]);
for(const side of [p.lower,p.upper]){
  near(side.witness[0][0]+side.witness[0][1],side.feasible_W);
  check(Math.abs(side.witness[0][0]-.30)<.01000001);
}

function plan(incident_W,gain){
  const receiver={id:"p",incident_W:[1,1,0,0],response:[1,0,0,0]};
  const control={...receiver,id:"extra",source:"synthetic",incident_W,error_W:.01,gain};
  return fit({...q,receiver,control,observations:[only],fit_radius:1,max_steps:1500}).prediction.control;
}
const opposite=plan([1,-1,0,0],-1),repeat=plan([1,0,0,0],2);
near(opposite.maximum_width_W,.06,1e-6);
near(opposite.offset_W[0],.57,1e-6);
near(opposite.offset_W[1],.63,1e-6);
near(plan([1,1,0,0],1).maximum_width_W,.02,1e-8);
check(repeat.witness_overlap&&repeat.unresolved_width_W>.6199);
const signed=plan([1,0,0,0],1);
near(signed.offset_W[0],-.32,1e-6);
near(signed.offset_W[1],.32,1e-6);

function rotatedControl(s,angle){
  const receiver={id:"p",incident_W:[1,1,0,0],response:[1,0,0,0]};
  const control={...receiver,id:"extra",source:"synthetic",incident_W:s,error_W:.01,
    generator_angle_error_deg:angle,gain:-1};
  return fit({...q,receiver,control,observations:[only],fit_radius:1,max_steps:1500}).prediction.control;
}
const tight=rotatedControl([1,-1,0,0],1),loose=rotatedControl([1,-1,0,0],5);
check(tight.maximum_width_W<.1&&loose.maximum_width_W>.1);
near(rotatedControl([1,0,0,1],5).angle_error_W,0);
// Two distinct passive channels, one common five-degree offset.
const delta=Math.PI/18;
const powers=[-1,1].map(sign=>{
  const first=[.3,sign*.3*Math.sin(delta),-sign*.3*Math.cos(delta),0];
  const matrix=[first,...Array.from({length:3},()=>[0,0,0,0])];
  check(require("../os_photonics/mueller.cjs").diagnose(matrix,1e-12).status==="physical");
  near(first[0]-first[1]*Math.cos(delta)-first[2]*Math.sin(delta),.3);
  return first[0]+first[1];
});
check(powers[1]-powers[0]>.1);
