'use strict'
const transport=require('./raytransport.cjs')

// Coefficients are fractions of the incident unit watt for one
// spot and one ray. The transport weights refer to the uncut beam.
const valid=v=>Number.isFinite(v)&&v>=0&&v<=1
function pair(x){
  if(valid(x))return [x,x]
  if(!Array.isArray(x)||x.length!==2||!x.every(valid)||x[0]>x[1])
    throw Error('Expected ordered pickup bounds in [0,1]')
  return x
}

// Two templates, response shared over all other wavelengths within each spot.
// The four nonnegative grouped weights are t, p0-t, Q-t and p1-Q+t.
function pickup(m,p,Q,range){
  const out=m.background_response??[0,0]
  if(p.length!==2||!Array.isArray(out)||out.length!==2)
    throw Error('Uncertain pickup and leakage require exactly two spots')
  const [a,b]=m.response.map(pair),[c,d]=out.map(pair)
  let lo=Math.max(0,Q-p[1]),hi=Math.min(Q,p[0])
  for(const k of [0,1]){
    const slope=a[k]-b[k]-c[k]+d[k]
    const intercept=b[k]*Q+c[k]*p[0]+d[k]*(p[1]-Q)
    const sign=k?-1:1
    const bound=sign*(range[1-k]-intercept)+1e-13
    if(sign*slope>0)hi=Math.min(hi,bound/(sign*slope))
    else if(sign*slope<0)lo=Math.max(lo,bound/(sign*slope))
    else if(bound<0)return null
  }
  return lo<=hi?[lo,hi]:null
}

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
       typeof m.source!=='string'||!m.source.trim()||
       !Number.isFinite(m.wavelength_nm)||m.wavelength_nm<=0||
       !rows.some(r=>r.wavelength_nm===m.wavelength_nm)||
       !Array.isArray(m.range_W)||m.range_W.length!==2||
       !m.range_W.every(x=>Number.isFinite(x)&&x>=0&&x<=P)||m.range_W[0]>m.range_W[1])
      throw Error('Require a calibrated simultaneous unsaturated wavelength monitor')
    let range=m.range_W.map(x=>x/P),weights=m.response
    if(m.background_response!==undefined||!weights.every(valid)){
      const Q=rows.reduce((s,r,j)=>s+(r.wavelength_nm===m.wavelength_nm?q[j]:0),0)
      range=pickup(m,p,Q,range)
      if(!range)return {status:'incompatible',source,quantity,power_W:P}
      weights=[1,0]
    }
    M=weights.map(v=>rows.map(r=>r.wavelength_nm===m.wavelength_nm?v:0))
    options.monitor={source:m.source,quantity:'T',wavelength_nm:m.wavelength_nm,range}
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
