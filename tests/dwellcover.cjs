"use strict"
const cover=require("../os_photonics/dwellcover.cjs")
const q=require("../os_photonics/examples.cjs").dwellcover
const check=v=>{if(!v)throw Error("continuous dwell check failed")}
const inside=(r,x)=>r.ranges_nm.some(([a,b])=>a<=x&&x<=b)
const [u,probe,v]=q.observations
for(const row of [u,v])check(inside(cover({...q,observations:[row]}),47))
const joint=cover(q)
check(!inside(joint,47)&&inside(joint,60)&&!inside(joint,71))
check(joint.rejected.every(r=>r.maximum<r.observed_min))
const [a,b]=joint.probes[0].range
check(a<=.3372155&&b>=.3372155)
// Off-grid rate change. Integrate the exact analytic Airy primitive.
function primitive(d,w) {
  const x=4*Math.PI*d/w
  const angle=Math.atan(1.25*Math.tan(x))+Math.PI*Math.floor(x/Math.PI+.5)
  return d-.8*angle*w/(4*Math.PI)
}
const t=18.3,mid=t*.79,end=mid+(60-t)*1.21
const data=[u,v].map(o=>{
  const w=o.samples[0].wavelength_nm
  const p=primitive(mid,w)
  return {...o,abs_error:1e-11,value:(p/.79+(primitive(end,w)-p)/1.21)/60}
})
for(const panels of [80,180,400])check(inside(cover({...q,panels,observations:data}),end))
// Impossible pair by pointwise R + T = 1.
const bad={...u,id:"different",quantity:"T",value:.79}
check(cover({...q,observations:[u,bad]}).status==="excluded")

// Replay every recovered segment using the exact Airy antiderivative.
const verified=cover({...q,trial_nm:[53,60,66,67]})
for(const r of verified.trials) {
  if(r.endpoint_nm===67){check(r.status==="unresolved");continue}
  check(r.status==="witness")
  const h=r.step_nm
  check(r.seconds_per_tick.every(t=>h/t>=.5&&h/t<=1.5))
  check(Math.abs(r.seconds_per_tick.reduce((a,b)=>a+b,0)-60)<1e-11)
  for(const test of r.checks){
    const o=q.observations.find(x=>x.id===test.id),w=o.samples[0].wavelength_nm
    const value=r.seconds_per_tick.reduce((s,t,i)=>
      s+t*(primitive((i+1)*h,w)-primitive(i*h,w))/(60*h),0)
    check(Math.abs(value-test.value)<=test.error&&Math.abs(value-o.value)<=o.abs_error)
  }
}
check(verified.trials[2].probes[0].value-verified.trials[0].probes[0].value>.04)
