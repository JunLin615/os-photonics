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

{
  const counted={"task":"phasefit","source":"synthetic","stationary":true,"cross_limit_W":3e-16,"counting":{"source":"synthetic detector","model":"poisson","alpha":0.05,"wavelength_nm":532,"qe":[0.7,0.6]},"frames":[{"seconds":10,"phase_rad":0,"phase_error_rad":0.001,"saturated":false,"plus_e":1204,"minus_e":9529},{"seconds":10,"phase_rad":1.5707963267948966,"phase_error_rad":0.001,"saturated":false,"plus_e":6891,"minus_e":4655},{"seconds":10,"phase_rad":3.141592653589793,"phase_error_rad":0.001,"saturated":false,"plus_e":11062,"minus_e":1080},{"seconds":10,"phase_rad":4.71238898038469,"phase_error_rad":0.001,"saturated":false,"plus_e":5375,"minus_e":5954}]}
  const o=run(counted)
  check(o.imag_W[0]>0&&o.imag_W[0]<4.05e-17&&o.imag_W[1]>4.05e-17)
  const uniform={...counted,counting:{...counted.counting,qe:[1,1]}}
  const unit=6.62607015e-34*299792458/532e-9
  const threshold=Math.log(16/.05)
  // Minus channel has zero events. Its upper bound is exactly the
  // inverse zero-event probability. Recover both plus endpoints.
  for(const k of [0,1,100,1e9]){
    const frames=uniform.frames.map(f=>({...f,seconds:1,plus_e:k,minus_e:0}))
    const {balanced_W:y,error_W:e}=run({...uniform,frames}).converted[0]
    const a=(y-e)/unit+threshold,b=(y+e)/unit
    if(!k)check(Math.abs(b-threshold)<1e-12&&Math.abs(a)<1e-12)
    else for(const x of [a,b]){
      const residual=x-k-k*Math.log(x/k)-threshold
      check(Math.abs(residual)<1e-5)
    }
  }
  for(const value of [-1,.5,1e9+1]){
    let refused=false
    try{run({...counted,frames:counted.frames.map(f=>({...f,plus_e:value}))})}catch{refused=true}
    check(refused)
  }
}
