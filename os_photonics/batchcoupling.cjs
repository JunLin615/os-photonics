'use strict'
const transport=require('./raytransport.cjs')

// Coefficients are fractions of the incident unit watt for one
// spot and one ray. The transport weights refer to the uncut beam.
module.exports=function couple(spec,rows,total,coefficients) {
  const {source,spots,allowed,quantity,power_W:P}=spec
  const mass=spots.reduce((s,g)=>s+g.weight,0)
  const p=spots.map(g=>g.weight/mass),q=rows.map(r=>r.weight/total)
  const options={source,allowed,quantity:quantity==='selected_A'?'A':quantity}
  let M
  if(spec.monitor!==undefined){
    const m=spec.monitor
    if(!m||m.saturated!==false||m.simultaneous!==true||
       !Array.isArray(m.response)||m.response.length!==p.length||
       !m.response.every(x=>Number.isFinite(x)&&x>=0&&x<=1)||
       !rows.some(r=>r.wavelength_nm===m.wavelength_nm)||
       !Array.isArray(m.range_W)||m.range_W.length!==2||
       !m.range_W.every(x=>Number.isFinite(x)&&x>=0&&x<=P))
      throw Error('Require a calibrated simultaneous unsaturated wavelength monitor')
    M=m.response.map(v=>rows.map(r=>r.wavelength_nm===m.wavelength_nm?v:0))
    options.monitor={source:m.source,quantity:'T',wavelength_nm:m.wavelength_nm,
                     range:m.range_W.map(x=>x/P)}
  }
  function optimize(side){
    const a=coefficients.map(row=>row.map(pair=>pair[side]))
    const result=transport(options,p,q,a,M)
    const model=M?result.conditioned:result
    if(M&&model.status!=='bounded')return {status:model.status}
    const {flow,dual,residual}=side?model.maximum:model.minimum
    // Re-evaluate both ends on this same assignment. The optimized
    // enclosures need not be attainable by one common coating profile.
    const range_W=[0,1].map(k=>P*flow.reduce((v,r,i)=>v+
      r.reduce((s,f,j)=>s+f*coefficients[i][j][k],0),0))
    return {flow,dual,residual,range_W,bound_W:P*(M?model.target_range:model.range)[side]}
  }
  const lower=optimize(0),upper=optimize(1)
  if(lower.status||upper.status)return {source,quantity,power_W:P,
    status:lower.status===upper.status?lower.status:'unresolved'}
  return {source,quantity,status:'bounded',monitor:spec.monitor,power_W:P,spot_fractions:p,sample_fractions:q,coefficients,
          range_W:[lower.bound_W,upper.bound_W],lower,upper}
}
