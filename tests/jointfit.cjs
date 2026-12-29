'use strict'
const fit=require('../os_photonics/jointfit.cjs')
const data=require('../os_photonics/examples.cjs').jointfit
const check=x=>{ if (!x) throw Error('joint calibration regression') }
const r=fit(data)
check(r.retained.length===2 && r.profile.every(s=>s.fit_chi2<1e-15))
check(r.profile[0].hypothesis==='shift2' && r.profile[1].hypothesis==='shift0')
check(r.predictions[0].span>1e-5)
const held=r.scores.find(s=>s.index===1 && s.hypothesis==='shift0')
check(held.ellipsometry_holdout>5)
const samples=JSON.parse(JSON.stringify(data.samples))
samples[1].observation.delta_deg+=45
check(JSON.stringify(fit({...data,samples}).profile)===JSON.stringify(r.profile))
const hypotheses=data.hypotheses.map((h,i)=>({...h,penalty_chi2:i*4}))
const prior=fit({...data,hypotheses})
check(prior.indices.length===1 && prior.indices[0]===1)
const weak=fit({...data,amplitude_floor:10})
check(weak.status==='unresolved' && !weak.indices.length)
for (const invalid of [{hypotheses:[{...hypotheses[0],offsets:[]}]},
    {samples:[{...samples[0],observation:{...samples[0].observation,specimen:'other'}}]}]) {
  let rejected=false
  try { fit({...data,...invalid}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected)
}
