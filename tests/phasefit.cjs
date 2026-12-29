"use strict"
const run=require("../os_photonics/phasefit.cjs")
const q=require("../os_photonics/examples.cjs").phasefit
const check=v=>{if(!v)throw Error("phase interval")}
const exact=q.frames.map(f=>({...f,phase_error_rad:0}))
const out=run({...q,frames:exact})
for(const [axis,i] of [[out.real_W,0],[out.imag_W,1]]){
  const mean=(exact[i].balanced_W-exact[i+2].balanced_W)/4
  for(let j=0;j<2;j++)check(Math.abs(axis[j]-mean-(2*j-1)*1e-14)<1e-24)
}
const varied=run(q)
check(varied.status==="bounded"&&varied.real_W[0]>0&&varied.imag_W[1]<0)
for(const theta of [-3.14,-1.2,0,1.57,3.14]){
  const frames=q.frames.map((f,i)=>({...f,phase_rad:i*1.23,
    balanced_W:1e-12+3e-12*Math.cos(theta-i*1.23+(-1)**i*.01)}))
  const {amplitude_W:[a,b],phase_rad:[l,h]}=run({...q,frames})
  check(a<=1.5e-12&&b>=1.5e-12)
  check([-1,0,1].some(k=>theta+2*Math.PI*k>=l&&theta+2*Math.PI*k<=h))
}
check(run({...q,frames:exact.map(f=>({...f,balanced_W:0}))}).phase_rad===null)
check(run({...q,frames:[exact[0],exact[2],exact[0]]}).reason==="phase_rank")
check(run({...q,frames:exact.concat({...exact[0],balanced_W:2e-12})}).reason==="inconsistent_frames")
check(run({...q,stationary:false}).reason==="stationarity")
