"use strict"
const solve=require("../os_photonics/modeexposure.cjs")
const q=require("../os_photonics/examples.cjs").modeexposure
const near=(a,b,e=1e-11)=>{if(!(Math.abs(a-b)<=e))throw Error(a+" != "+b)}
const out=solve(q)
near(out.coupled,.5)
near(out.temporal_variance,.5)
near(out.fractions[0],.375)
const common=solve({...q,zones:q.zones.map(z=>({...z,z_nm:q.zones[0].z_nm}))})
near(common.coupled,1)
near(common.temporal_variance,1)
const fixed=solve({...q,zones:q.zones.map((z,i)=>({...z,z_nm:Array(3).fill(i*633/4)}))})
near(fixed.coupled,0)
near(fixed.temporal_variance,0)
if(solve({...q,window_s:[-1,0]}).reason!=="coverage")throw Error("coverage")
// Midpoint controls for a partial exposure and unequal weights.
const gate={source:"synthetic",interpolation:"linear",transmission:[.3,1,.4]}
const v=solve({...q,gate,window_s:[.1,.7],zones:[q.zones[0],{...q.zones[1],weight:3}]})
let n=20000,p=0,m=0,f=0
for(let i=0;i<n;i++){
  const t=.1+.6*(i+.5)/n,u=2*Math.min(t,1-t),w=u+(1-u)*(t<.5?.3:.4)
  const phase=Math.PI*(2*u-1),x=Math.cos(phase),y=-.5*Math.sin(phase)
  m+=w;p+=w*(x*x+y*y);f+=w*((1-y)**2+x*x)/4
}
near(v.coupled,p/m,1e-8)
near(v.fractions[0],f/m,1e-8)
near(v.expected_e[0]+v.expected_e[1]+v.rejected_e,1e6*.6*m/n,.01)

const bound=e=>({source:"synthetic",acceleration_nm_s2:0,sample_error_nm:e})
const trial={...q,interpolation:"bounded_acceleration",common_bound:bound(25),
  zones:q.zones.map(z=>({...z,z_nm:[0,0,0],motion_bound:bound(0)}))}
const locked=solve(trial)
near(locked.coupled[0],1)
near(locked.coupled[1],1)
near(locked.rejected_e[1],0)
if(locked.fractions[0][0]>.27)throw Error("common phase disappeared")
const flex=solve({...trial,zones:trial.zones.map(z=>({...z,motion_bound:bound(10)}))})
for(const d of [-25,25])for(const e of [-10,10]){
  const a=4*Math.PI*d/633,b=4*Math.PI*e/633
  const power=Math.cos(b)**2
  const port=(1+power-2*Math.sin(a)*Math.cos(b))/4
  if(!(flex.coupled[0]<=power&&power<=flex.coupled[1]&&
    flex.fractions[0][0]<=port&&port<=flex.fractions[0][1]))throw Error("missed corner")
}
if(solve({...q,interpolation:"bounded_acceleration"}).status!=="unresolved")throw Error("missing bounds")

const partial={"task":"modeexposure","source":"synthetic triangle","clock":"trigger s","frame":"fixed normal incidence mirror at z=0","positive":"away","interpolation":"linear","wavelength_nm":633,"window_s":[0,1],"theta_rad":0,"rate_e_s":1000000,"times_s":[0,0.5,1],"zones":[{"id":"left","weight":1,"z_nm":[0,0,0]}],"coverage":{"source":"synthetic","minimum_weight":0.8}}
const interval=solve(partial)
near(interval.coupled[0],.36)
near(interval.fractions[0][0],.64)
near(interval.fractions[1][1],.04)
near(interval.area_expected_e[1][1],200000,1e-5)
const inside=(x,[a,b])=>{if(!(a<=x&&x<=b))throw Error("partial coverage")}
for(const z_nm of [[0,0,0],[158.25,158.25,158.25],[-100,13,500]]){
  const full=solve({...partial,coverage:undefined,zones:[{...partial.zones[0],weight:4},
    {id:"unseen",weight:1,z_nm}]})
  inside(full.coupled,interval.coupled)
  full.expected_e.forEach((x,i)=>inside(x,interval.expected_e[i]))
  full.area_expected_e.forEach((x,i)=>inside(x,interval.area_expected_e[i]))
}
