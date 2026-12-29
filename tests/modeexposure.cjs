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
