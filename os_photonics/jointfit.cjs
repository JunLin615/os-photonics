'use strict'
const calibrate=require('./calibrate.cjs')
const ellipsometry=require('./ellipsometry.cjs')
function check(x,m) { if (!x) throw new RangeError(m) }

// A calibration hypothesis is shared by every exposure from an instrument.
// Offsets shift the forward model. The original observations stay untouched.
module.exports=function jointfit({candidates,observations,samples,reference,
  hypotheses,delta_chi2,process=[],correlations={},amplitude_floor,probes=[]}) {
  check(Array.isArray(hypotheses) && hypotheses.length &&
    Number.isFinite(delta_chi2) && delta_chi2>=0,'Invalid calibration search')
  check(Array.isArray(samples) && samples.some(s=>s.observation?.split==='fit') &&
    samples.every(s=>s.observation),'Require identified ellipsometric data with a fit subset')
  const all=[...observations,...samples.map(s=>s.observation)]
  check(new Set(all.map(r=>r.id)).size===all.length,'Duplicate observation')
  check(new Set(all.map(r=>r.specimen)).size===1,'Use the same physical specimen')
  const instruments=new Set(all.map(r=>r.instrument))
  const seen=new Set(), scores=[]
  let rejected
  for (const {id,source,offsets,penalty_chi2=0} of hypotheses) {
    check([id,source].every(s=>typeof s==='string' && s.trim()) && !seen.has(id) &&
      Number.isFinite(penalty_chi2) && penalty_chi2>=0,'Invalid calibration metadata')
    seen.add(id)
    const map=new Map()
    for (const row of offsets) {
      const {instrument,angle_deg,wavelength_nm}=row
      check(instruments.has(instrument) && !map.has(instrument) &&
        [angle_deg,wavelength_nm].every(Number.isFinite),'Invalid instrument offset')
      map.set(instrument,row)
    }
    check(map.size===instruments.size,'Give explicit offsets for every instrument')
    function shift(s,instrument) {
      const v=map.get(instrument)
      return {...s,wavelength_nm:s.wavelength_nm+v.wavelength_nm,angle_deg:s.angle_deg+v.angle_deg}
    }
    const power=calibrate({candidates,process,correlations,delta_chi2,
      observations:observations.map(r=>({...r,samples:r.samples.map(s=>shift(s,r.instrument))}))})
    rejected=power.rejected
    const shifted=samples.map(s=>shift(s,s.observation.instrument))
    for (const {index,fit_chi2,holdout_chi2,residuals} of power.scores) {
      const phase=ellipsometry({stack:candidates[index],reference,amplitude_floor,samples:shifted})
      const total=phase.fit_score===null ? null : phase.fit_score+fit_chi2+penalty_chi2
      check(total===null || Number.isFinite(total),'Unresolved joint score')
      scores.push({index,hypothesis:id,fit_chi2:total,penalty_chi2,
        power_fit:fit_chi2,power_holdout:holdout_chi2,
        ellipsometry_fit:phase.fit_score,ellipsometry_holdout:phase.holdout_score,
        power_residuals:residuals,angle_residuals:phase.residuals})
    }
  }
  const ranked=scores.filter(s=>s.fit_chi2!==null).sort((a,b)=>a.fit_chi2-b.fit_chi2)
  const retained=ranked.filter(s=>s.fit_chi2<=ranked[0].fit_chi2+delta_chi2)
    .map(({index,hypothesis})=>({index,hypothesis}))
  const indices=[...new Set(retained.map(s=>s.index))]
  const profile=candidates.map((_,index)=>{
    const s=ranked.find(v=>v.index===index)
    return s ? {index,hypothesis:s.hypothesis,fit_chi2:s.fit_chi2} : null
  })
  // Probes specify true operating coordinates, independent of instrument offsets.
  const predictions=indices.length ? probes.map(row=>{
    const values=indices.map(i=>calibrate.weightedPower(candidates[i],row))
    const min=Math.min(...values), max=Math.max(...values)
    return {values,min,max,span:max-min}
  }) : []
  return {hypotheses,scores,rejected,profile,retained,indices,predictions,
    status:indices.length?'scored':'unresolved'}
}
