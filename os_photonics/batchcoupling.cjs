'use strict'
const transport=require('./raytransport.cjs')

// Coefficients are fractions of the incident unit watt for one
// spot and one ray. The transport weights refer to the uncut beam.
module.exports=function couple(spec,rows,total,coefficients) {
  const {source,spots,allowed,quantity,power_W:P}=spec
  const mass=spots.reduce((s,g)=>s+g.weight,0)
  const p=spots.map(g=>g.weight/mass),q=rows.map(r=>r.weight/total)
  const options={source,allowed,quantity:quantity==='selected_A'?'A':quantity}
  function optimize(side){
    const a=coefficients.map(row=>row.map(pair=>pair[side]))
    const result=transport(options,p,q,a)
    const {flow,dual,residual}=side?result.maximum:result.minimum
    // Re-evaluate both ends on this same assignment. The optimized
    // enclosures need not be attainable by one common coating profile.
    const range_W=[0,1].map(k=>P*flow.reduce((v,r,i)=>v+
      r.reduce((s,f,j)=>s+f*coefficients[i][j][k],0),0))
    return {flow,dual,residual,range_W,bound_W:P*result.range[side]}
  }
  const lower=optimize(0),upper=optimize(1)
  return {source,quantity,power_W:P,spot_fractions:p,sample_fractions:q,coefficients,
          range_W:[lower.bound_W,upper.bound_W],lower,upper}
}
