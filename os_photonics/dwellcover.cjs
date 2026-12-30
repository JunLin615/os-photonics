"use strict"
const compile=require("./marginbound.cjs").compile
const check=(ok,msg)=>{if(!ok)throw Error(msg)}
const named=x=>typeof x==="string"&&x.trim()
const positive=x=>Number.isFinite(x)&&x>0

module.exports=function dwellcover({source,kind,instrument,specimen,base,layer,
    rate_nm_s,duration_s:t,limit_nm:L,panels:N=256,directions:D=64,observations,trial_nm=[],segments=256,export_panels=false}){
  check([source,instrument,specimen].every(named)&&["measured","synthetic"].includes(kind)&&
    positive(t)&&positive(L)&&Number.isInteger(N)&&N>0&&N<=2048&&Number.isInteger(D)&&
    D>=4&&D<=512&&D%4===0&&Array.isArray(rate_nm_s)&&rate_nm_s.length===2&&
    rate_nm_s.every(positive)&&rate_nm_s[1]>=rate_nm_s[0],"Check metadata, duration, rates and budget")
  const [slow,fast]=rate_nm_s
  const h=L/N,low=h/(fast*t),high=h/(slow*t)
  check(positive(low)&&positive(high)&&Array.isArray(base.layers)&&
    base.layers.every(l=>Number.isFinite(l.thickness_nm)&&l.thickness_nm>=0)&&
    Object.keys(base).every(k=>["incident_n","substrate_n","layers"].includes(k))&&
    Object.keys(layer).length===1&&layer.n!==undefined,"Use one transparent growing layer on a fixed stack")
  const stack={...base,layers:[{n:layer.n,thickness_nm:0},...base.layers]}
  const box=[[1,1],[0,0],...base.layers.map(()=>[0,0])]
  const ids=new Set()
  let work=0
  function response(o) {
    check(named(o.id)&&!ids.has(o.id)&&["fit","probe"].includes(o.split)&&
      ["R","T"].includes(o.quantity)&&Array.isArray(o.samples)&&o.samples.length&&
      o.window_s===undefined,"Use distinct full-duration fits or instantaneous final probes")
    ids.add(o.id)
    if(o.split==="fit")check(Number.isFinite(o.value)&&Number.isFinite(o.abs_error)&&o.abs_error>=0,
      "Use absolute observation bounds")
    work+=o.samples.length*stack.layers.length*N
    check(work<=2e5,"Reduce stack or sample count")
    const total=o.samples.reduce((a,s)=>a+s.weight,0)
    check(positive(total),"Invalid spectral weight")
    const rays=o.samples.map(s=>{
      check(positive(s.weight)&&positive(s.wavelength_nm)&&["s","p"].includes(s.polarization)&&
        Number.isFinite(s.angle_deg)&&s.angle_deg>=0&&s.angle_deg<90&&s.coherence===undefined,"Invalid ray")
      return {range:compile(stack,s),w:s.weight/total}
    })
    const ranges=Array.from({length:N},(_,i)=>{
      box[1]=[i*h,(i+1)*h]
      let a=0,b=0
      for(const ray of rays){
        const [u,v]=ray.range(box)
        a+=ray.w*u;b+=ray.w*v
      }
      check(Number.isFinite(a+b)&&a<=b,"Unresolved reflection range")
      return o.quantity==="R"?[a,b]:[1-b,1-a]
    })
    return {...o,ranges}
  }
  const rows=observations.map(response),fit=rows.filter(o=>o.split==="fit")
  check(fit.length===1||fit.length===2,"Use one or two simultaneous fits")
  const count=fit.length===1?2:D
  check(count*N*N<=4e7,"Reduce panels or directions")
  const bins=Array.from({length:N},(_,i)=>i).filter(i=>i*low<=1+1e-12&&(i+1)*high>=1-1e-12)
  const rejected=[]
  const possible=new Set(bins)
  for(let j=0;j<count&&possible.size;j++){
    const d=count===2?[j?-1:1]:[Math.cos(2*Math.PI*j/count),Math.sin(2*Math.PI*j/count)]
    const observed=fit.reduce((s,o,k)=>s+d[k]*o.value-Math.abs(d[k])*o.abs_error,0)
    check(Number.isFinite(observed),'Invalid projected observation')
    const upper=fit[0].ranges.map((_,i)=>fit.reduce((s,o,k)=>s+d[k]*o.ranges[i][+(d[k]>0)],0))
    const order=upper.map((_,i)=>i).sort((i,j)=>upper[j]-upper[i])
    const prefix=[0]
    for(const u of upper)prefix.push(prefix.at(-1)+u*low)
    for(const i of possible){
      // Must traverse [0,i*h]. May stop anywhere in the last panel.
      let remaining=1-i*low,value=prefix[i]
      for(const k of order)if(k<=i&&remaining>0){
        const f=Math.min(remaining,k<i?high-low:high)
        value+=upper[k]*f
        remaining-=f
      }
      check(Math.abs(remaining)<1e-9,"Unresolved time budget")
      if(value+1e-9<observed){
        rejected.push({panel:i,direction:d,maximum:value,observed_min:observed})
        possible.delete(i)
      }
    }
  }
  const ranges_nm=[]
  for(const i of possible){
    const a=Math.max(i*h,slow*t),b=Math.min((i+1)*h,fast*t,L)
    if(b<a)continue
    if(ranges_nm.length&&ranges_nm.at(-1)[1]===a)ranges_nm.at(-1)[1]=b
    else ranges_nm.push([a,b])
  }
  check(typeof export_panels==="boolean","Expected boolean export_panels")
  const endpoints=rows.filter(o=>o.split==="probe")
  const export_rows=export_panels?[...possible].map(i=>({
    range_nm:[Math.max(i*h,slow*t),Math.min((i+1)*h,fast*t,L)],
    bounds:endpoints.map(o=>o.ranges[i])
  })).filter(row=>row.range_nm[0]<=row.range_nm[1]):undefined
  const probes=rows.filter(o=>o.split==="probe").map(o=>{
    const r=[...possible].map(i=>o.ranges[i])
    return {id:o.id,range:r.length?[Math.min(...r.map(x=>x[0])),Math.max(...r.map(x=>x[1]))]:null}
  })
  check(Array.isArray(trial_nm)&&trial_nm.every(x=>positive(x)&&x<=L)&&
    Number.isInteger(segments)&&segments>=2&&segments<=2048&&trial_nm.length<=16&&
    (trial_nm.length===0||fit.every(o=>positive(o.abs_error)))&&
    trial_nm.length*(segments+1)*work/N<=1e5,"Check trial endpoints, positive errors or segment budget")
  const trials=trial_nm.map(d=>require("./dwellwitness.cjs")(stack,rows,fit,t,rate_nm_s,d,segments))
  check(trials.every(v=>v.status!=="witness"||ranges_nm.some(([l,h])=>l<=v.endpoint_nm&&v.endpoint_nm<=h)),
    "Witness outside endpoint enclosure")
  return {source,kind,instrument,specimen,trials,...(export_panels?{endpoint_panels:export_rows}:{}),status:ranges_nm.length?"possible":"excluded",
    fit_ids:fit.map(o=>o.id),step_nm:h,ranges_nm,probes,rejected}
}
