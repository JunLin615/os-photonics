"use strict"
const solve=require("../os_photonics/jonesfit.cjs")
const q=require("../os_photonics/examples.cjs").jonesfit
const check=x=>{if(!x)throw Error("complex projection regression")}
const fit=solve(q)
check(fit.status==="passive_cover"&&fit.holdouts[0].overlap)
check(fit.singular_range[0]<.8&&fit.singular_range[1]>.8&&fit.singular_range[1]<.805)
for(let i=0;i<2;i++)for(let j=0;j<2;j++){
  const values=[.4,i===j?.2:-.2]
  const bounds=fit.envelope[i][j]
  check(values.every((v,k)=>bounds[k][0]<v&&bounds[k][1]>v&&Math.abs(v-fit.center[i][j][k])<1e-14))
}
const clone=()=>JSON.parse(JSON.stringify(q))
const wrong=clone()
wrong.observations[1].scale_W=[-2e-12,0]
check(solve(wrong).status==="holdout_mismatch"&&solve(wrong).holdouts[0].gap_W[1]>7e-13)
check(solve({...q,common_reference:false}).status==="unresolved")
const changed=clone()
changed.observations[4].frames[0].saturated=true
const masked=solve(changed)
check(masked.status==="holdout_unresolved"&&JSON.stringify(masked.center)===JSON.stringify(fit.center))
// Each element passes the unit bound. The all-0.6 matrix still has
// largest singular value 1.2, incompatible with a passive sample.
const impossible=clone()
for(const row of impossible.observations.slice(0,4)){
  row.scale_W=[2e-12,0]
  row.frames.forEach((f,i)=>{f.balanced_W=2.4e-12*[1,0,-1,0][i]})
}
check(solve(impossible).status==="nonpassive")

// Each column and either individual port obey the power budget.
// Only a joint circular probe reveals the impossibility.
const joint=clone()
joint.observations=joint.observations.slice(0,4)
for(const row of joint.observations){
  row.scale_W=[2e-12,0]
  const phasors=row.incident?[0,1,0,-1]:[1,0,-1,0]
  row.frames.forEach((f,i)=>{f.balanced_W=row.analyzer?0:2.4e-12*phasors[i]})
}
joint.other_port={frame:"separate exit",common_reference:true,same_input_basis:true,
  orthogonal_output:true,observations:joint.observations}
const combined=solve(joint)
check(combined.first.status==="passive_cover"&&combined.second.status==="passive_cover")
check(combined.status==="nonpassive"&&combined.maximum_power[0]>1.4)
check(combined.nominal_basis_power.every(v=>Math.abs(v-.72)<1e-12))
check(Math.abs(combined.nominal_peak-1.44)<1e-12)
const [[xr,xi],[yr,yi]]=combined.nominal_peak_input
check(Math.abs(yr-xi)+Math.abs(yi+xr)<1e-12)
