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
  function form([r,s,u,v],k){
    return [r[k]-s[k]-u[k]+v[k],s[k]*Q+u[k]*p[0]+v[k]*(p[1]-Q)]
  }
  let reference
  if(m.ratio){
    const {numerator_e:N,denominator_e:D,response:r,background_response:bg}=m.ratio
    const counts=x=>Array.isArray(x)&&x.length===2&&x.every(n=>Number.isFinite(n)&&n>=0&&n<=1e16)&&x[0]<=x[1]
    if(range||!counts(N)||!counts(D)||D[0]<=0||![r,bg].every(x=>Array.isArray(x)&&x.length===2))
      throw Error('Use only simultaneous positive-reference counts with both response pairs')
    range=[N[0]/D[1],N[1]/D[0]]
    if(!range.every(Number.isFinite)||range[1]>1e10)throw Error('Unresolved ratio')
    reference=[...r,...bg].map(pair)
    const [s,v]=form(reference,0)
    if(Math.min(s*lo+v,s*hi+v)<1e-10)throw Error('Potentially dark reference')
  }
  for(const k of [0,1]){
    let [slope,intercept]=form([a,b,c,d],k)
    if(reference){
      const [s,v]=form(reference,1-k),y=range[1-k],scale=Math.max(1,y)
      slope=(slope-y*s)/scale
      intercept=(intercept-y*v)/scale
    }
    const sign=k?-1:1
    const bound=sign*((reference?0:range[1-k])-intercept)+1e-13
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
       (m.ratio===undefined&&(!Array.isArray(m.range_W)||m.range_W.length!==2||
       !m.range_W.every(x=>Number.isFinite(x)&&x>=0&&x<=P)||m.range_W[0]>m.range_W[1]))||
       (m.ratio!==undefined&&(!m.ratio||m.range_W!==undefined)))
      throw Error('Require a calibrated simultaneous unsaturated wavelength monitor')
    let range=m.range_W?.map(x=>x/P),weights=m.response
    if(m.ratio||m.background_response!==undefined||!weights.every(valid)){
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
  // Bound the requested wavelength's share of the received power.
  // For each endpoint take opposite coefficient bounds for the
  // wavelength and its complement. Both use the same assignment.
  function share(wavelength_nm){
    const target=rows.map(r=>r.wavelength_nm===wavelength_nm)
    if(!Number.isFinite(wavelength_nm)||wavelength_nm<=0||!target.some(Boolean))
      throw Error('Select a sampled wavelength for power share')
    const floor=lower.bound_W/P
    if(!(floor>1e-10))return {wavelength_nm,status:'unresolved'}
    function endpoint(side){
      const sign=side?-1:1
      const response=coefficients.map(r=>r.map((c,j)=>c[target[j]?side:1-side]))
      let fraction=.5
      for(let step=0;step<32;step++){
        const cost=response.map(r=>r.map((c,j)=>c*(Number(target[j])-fraction)))
        const result=transport(options,p,q,cost,M)
        const model=M?result.conditioned:result
        if(M&&model.status!=='bounded')return null
        const {flow,dual}=side?model.maximum:model.minimum
        let signal=0,other=0
        flow.forEach((r,i)=>r.forEach((f,j)=>{
          if(target[j])signal+=f*response[i][j]
          else other+=f*response[i][j]
        }))
        const value=signal/(signal+other)
        if(!valid(value))return null
        if(Math.abs(value-fraction)<1e-11){
          // sign*(S-fraction*D) >= sign*dual-pad. Divide a
          // negative residual by a global lower bound on D.
          const slack=Math.max(0,(M?1e-9:1e-10)-sign*dual)/floor
          return {flow,signal_W:P*signal,other_W:P*other,value,dual,trial:fraction,
                  bound:Math.max(0,Math.min(1,fraction-sign*slack))}
        }
        fraction=value
      }
      return null
    }
    const low=endpoint(0),high=endpoint(1)
    if(!low||!high||low.bound>high.bound)return {wavelength_nm,status:'unresolved'}
    return {wavelength_nm,status:'bounded',range:[low.bound,high.bound],low,high}
  }
  const spectral_share=spec.share_nm===undefined?undefined:share(spec.share_nm)
  return {source,quantity,spectral_share,status:'bounded',monitor:spec.monitor,power_W:P,spot_fractions:p,sample_fractions:q,coefficients,
          range_W:[lower.bound_W,upper.bound_W],lower,upper}
}
