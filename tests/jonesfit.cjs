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

// Change one complex calibration, with all observed frames fixed.
const wide=clone()
wide.observations[1].scale_W=[-2e-12,0]
wide.observations[1].calibration={source:"synthetic",magnitude:[.99,1.01],phase_rad:.05}
check(solve(wide).holdouts[0].gap_W[1]>7.3e-13)
wide.observations[1].calibration.phase_rad=Math.PI
check(solve(wide).holdouts[0].overlap&&solve(wide).status==="passivity_unresolved")
for(const g of [.99,1,1.01])for(const d of [-.05,0,.05]){
  const shifted=clone()
  shifted.observations.forEach((o,j)=>{
    o.calibration={source:"synthetic",magnitude:[.99,1.01],phase_rad:.05}
    const z=o.scale_W
    // Supply the nominal scale, dividing the generating value by g exp(i d).
    o.scale_W=[(z[0]*Math.cos(d)+z[1]*Math.sin(d))/g,(z[1]*Math.cos(d)-z[0]*Math.sin(d))/g]
  })
  const result=solve(shifted)
  check(result.holdouts[0].overlap)
  check(result.singular_range[0]<=.8&&result.singular_range[1]>=.8)
  for(let i=0;i<2;i++)for(let j=0;j<2;j++)
    for(let k=0;k<2;k++){
      const [a,b]=result.envelope[i][j][k],v=fit.center[i][j][k]
      check(a<=v&&b>=v)
    }
}

// The same nominal rates at two exposures. Include both ports in the budget.
function counts(input,dose){
  const q=JSON.parse(JSON.stringify(input))
  q.counting={model:"poisson",alpha:.01,qe:[1,.5],source:"synthetic matched pair"}
  const energy=6.62607015e-34*299792458/(q.wavelength_nm*1e-9)
  for(const o of [...q.observations,...(q.other_port?.observations??[])])
    for(const f of o.frames){
      f.seconds=dose*energy/1e-12
      f.plus_e=Math.round(dose*(3+f.balanced_W*5e11))
      f.minus_e=Math.round(.5*dose*(3-f.balanced_W*5e11))
      delete f.balanced_W
      delete f.error_W
    }
  return q
}
const bright=solve(counts(joint,1e7)),dim=solve(counts(joint,50))
check(bright.status==="nonpassive"&&bright.maximum_power[0]>1.4&&dim.status==="passivity_unresolved")
check(bright.family_alpha===.01&&bright.channels===8&&bright.second.records[0].measurement.counting.alpha===.01/8)
const raw=counts(q,1e7)
check(solve(raw).records[4].measurement.counting.alpha===.002)
raw.observations[4].frames[1].saturated=true
check(solve(raw).status==="holdout_unresolved")
raw.counting.wavelength_nm=500
let rejected=false
try{solve(raw)}catch{rejected=true}
check(rejected)

// Real axes rotated by 45 degrees. Orthogonal eigenstate powers
// at 2 W are 1.28 and .32 W. Unpolarized light gives .8 W.
for(const [u,p] of [[2,1.28],[-2,.32],[0,.8],[1,1.04]]){
  const r=solve({...q,probe_stokes_W:[2,0,u,0]}).probe
  check(Math.abs(r.nominal_W-p)<1e-12&&r.bounds_W[0]<p&&r.bounds_W[1]>p)
}
for(const v of [-1,1]){
  const r=solve({...joint,probe_stokes_W:[1,0,0,v]})
  check(Math.abs(r.first.probe.nominal_W-.36*(1+v))<1e-12)
  check(r.second.probe.bounds_W[0]<=.36*(1+v)&&r.second.probe.bounds_W[1]>=.36*(1+v))
}
