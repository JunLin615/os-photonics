"use strict"
const solve=require("../os_photonics/piston.cjs")
const q=require("../os_photonics/examples.cjs").piston
const check=x=>{if(!x)throw Error("piston exposure")}
const near=(x,y)=>check(Math.abs(x-y)<1e-10)
const full=solve(q)
near(full.rms_nm,633/4/Math.sqrt(3))
near(full.coherence[0],0)
near(full.coherence[1],0)
const partial={...q,theta_rad:Math.PI/2,window_s:[.25,.625]}
const r=solve(partial)
near(r.coherence[0],-2/(3*Math.PI))
near(r.coherence[1],2/Math.PI)
near(r.fractions[0],.5-1/Math.PI)
near(r.expected_e[0]+r.expected_e[1],375000)
const reverse=solve({...partial,history_s_nm:q.history_s_nm.map(([t,z])=>[t,-z])})
near(reverse.fractions[0],r.fractions[1])
near(solve({...q,history_s_nm:[[0,158.25],[1,158.25]]}).fractions[0],0)
check(solve({...q,window_s:[-.01,1]}).reason==="coverage")
check(solve({...q,interpolation:"unknown"}).reason==="motion_between_samples")
let rejected=false
try{solve({...q,history_s_nm:[[1,0],[1,0]]})}catch{rejected=true}
check(rejected)

// J0 via its independent power series.
const A=Math.PI*Math.sqrt(2/3)
let J=1,term=1,old=Infinity
for(let i=1;i<24;i++){term*=-((A/(2*i))**2);J+=term}
for(const n of [32,64,128,256,512,1024,2048,4096]){
  const history_s_nm=Array.from({length:n+1},(_,i)=>[i/n,633/Math.sqrt(24)*Math.sin(2*Math.PI*i/n)])
  const v=solve({...q,history_s_nm})
  near(v.coherence[1],0)
  const e=Math.abs(v.coherence[0]-J)
  check(e<old*.26)
  old=e
  if(n===4096){
    check(e<3e-7&&Math.abs(v.rms_nm-full.rms_nm)<2e-5)
    check(Math.abs(v.fractions[0]-.459897)<1e-6)
  }
}
