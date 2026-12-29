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

const trial={...q,interpolation:"bounded_acceleration",theta_rad:Math.PI/2,
  history_s_nm:[[0,0],[1,0]],motion_bound:{source:"synthetic",acceleration_nm_s2:12,sample_error_nm:0}}
const v=solve(trial)
near(v.coherence_radius,4*Math.PI/633)
near(v.expected_e[0][0],1e6*(.5-2*Math.PI/633))
const clipped=solve({...trial,window_s:[0,.25]})
near(clipped.coherence_radius,4*Math.PI/633*5/8)
const missing=solve({...trial,motion_bound:undefined})
check(missing.status==="unresolved")
const hidden=solve({...trial,motion_bound:{...trial.motion_bound,acceleration_nm_s2:1e5}})
check(hidden.fractions[0][0]===0&&hidden.fractions[0][1]===1)
for(const n of [4,16,64,256]){
  const history_s_nm=Array.from({length:n+1},(_,i)=>[i/n,633/Math.sqrt(24)*Math.sin(2*Math.PI*i/n)+.1])
  const test=solve({...trial,theta_rad:0,history_s_nm,motion_bound:{source:"sine",
    acceleration_nm_s2:633/Math.sqrt(24)*(2*Math.PI)**2,sample_error_nm:.1}})
  const [a,b]=test.fractions[0]
  check(a<(1+J)/2&&b>(1+J)/2)
  check(Math.hypot(test.nominal.coherence[0]-J,test.nominal.coherence[1])<=test.coherence_radius)
}

const clock_offset={source:"synthetic alignment",range_s:[-.125,.625]}
const gate={...q,window_s:[.125,.375],history_s_nm:[[0,0],[1,316.5]],clock_offset}
const aligned=solve(gate)
near(aligned.fractions[0][0],.5-Math.SQRT2/Math.PI)
near(aligned.fractions[0][1],.5+1/Math.PI)
near(aligned.extrema_s[0],.25)
near(aligned.expected_e[0][0]+aligned.expected_e[1][1],250000)
check(solve({...gate,clock_offset:{...clock_offset,range_s:[-.2,.1]}}).reason==="clock_coverage")
const corners={...gate,theta_rad:.31,history_s_nm:[[0,0],[.17,120],[.6,-500],[1,20]]}
const [lo,hi]=solve(corners).fractions[0]
for(let j=0;j<=400;j++){
  const t=.75*j/400
  const f=solve({...corners,clock_offset:undefined,window_s:[t,t+.25]}).fractions[0]
  check(f>=lo-1e-10&&f<=hi+1e-10)
}
const both=solve({...gate,interpolation:"bounded_acceleration",motion_bound:trial.motion_bound})
near(both.motion_radius,4*Math.PI*1.5/633)
check(both.fractions[0][0]<aligned.fractions[0][0])

const shaped={"task":"piston","source":"synthetic triangle","clock":"trigger s","frame":"fixed normal incidence mirror at z=0","positive":"away","history_s_nm":[[0,-158.25],[0.5,158.25],[1,-158.25]],"interpolation":"linear","wavelength_nm":633,"window_s":[0,1],"theta_rad":1.5707963267948966,"rate_e_s":1000000,"gate":{"source":"synthetic","interpolation":"linear","transmission":[0,1,0]}}
const gated=solve(shaped)
near(gated.total_e,500000)
near(gated.mean_nm,633/12)
near(gated.rms_nm,full.rms_nm)
near(gated.coherence[1],1/Math.PI)
near(gated.fractions[0],.5-.5/Math.PI)
check(solve({...shaped,gate:{...shaped.gate,transmission:[0,0,0]}}).reason==="no_exposure")
const asymmetric={...shaped,window_s:[.11,.76],gate:{...shaped.gate,transmission:[.1,.95,.42]}}
const exactGate=solve(asymmetric)
let counts=0,bright=0
for(let i=0;i<20000;i++){
  const t=.11+.65*(i+.5)/20000,u=t<=.5?2*t:2-2*t
  const weight=(t<=.5?.1:.42)*(1-u)+.95*u
  counts+=weight
  bright+=weight*(1-Math.sin(Math.PI*(2*u-1)))/2
}
check(Math.abs(exactGate.fractions[0]-bright/counts)<1e-8)
check(Math.abs(exactGate.effective_s-.65*counts/20000)<1e-8)
const uncertainGate=solve({...asymmetric,interpolation:"bounded_acceleration",
  motion_bound:{source:"synthetic",acceleration_nm_s2:1,sample_error_nm:.1}})
check(uncertainGate.expected_e[0][0]<exactGate.expected_e[0]&&uncertainGate.expected_e[0][1]>exactGate.expected_e[0])

{
const envelopes=[[0,.3],[.85,1],[.25,.6]]
const boundsGate=solve({...asymmetric,gate:{...asymmetric.gate,bounds:envelopes}})
const corners=Array.from({length:8},(_,i)=>solve({...asymmetric,gate:{...asymmetric.gate,
  transmission:envelopes.map((x,j)=>x[(i>>j)&1])}}))
for(const key of ["fractions","coherence","expected_e"])for(let j=0;j<2;j++){
  const points=corners.map(x=>x[key][j])
  const [lo,hi]=boundsGate[key==="coherence"?"coherence_box":key][j]
  check(lo<=Math.min(...points)+1e-9&&hi>=Math.max(...points)-1e-9)
  check(Math.abs(lo-Math.min(...points))<1e-6&&Math.abs(hi-Math.max(...points))<1e-6)
}
const dark=solve({...shaped,gate:{...shaped.gate,bounds:[[0,1],[0,1],[0,1]]}})
check(dark.reason==="possible_dark_gate")

}
