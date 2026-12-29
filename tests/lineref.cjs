"use strict"
const run=require("../os_photonics/lineref.cjs")
const input=require("../os_photonics/examples.cjs").lineref
const check=x=>{if(!x)throw Error("reference bounds")}
const a=run(input), b=run({...input,M:{...input.M,net_mW:.1}})
for(const [row,x,q] of [[a,[.581,.619],[.963,1.039]],[b,[.480,.520],[.849,.913]]]){
  for(let i of [0,1]){
    check(Math.abs(row.x[i]-x[i])<.0005)
    check(Math.abs(row.q[i]-q[i])<.0005)
  }
}
for(const [k,v] of Object.entries({only_two_lines:false,flat_sample:false,M:null,
  R:{...input.R,response:[.1,.11]},S:{...input.S,response:[0,0]}})){
  check(run({...input,[k]:v}).status==="unresolved")
}
check(run({...input,M:{...input.M,net_mW:.2}}).reason==="inconsistent_reference")

for(const sign of [-1,1]){
  const change=(c,e)=>({...c,response_error:[e,e],net_mW:c.net_mW+sign*e})
  const bounded=run({...input,R:change(input.R,.002),M:change(input.M,.004),S:change(input.S,.003)})
  check(bounded.x[0]<=.6&&bounded.x[1]>=.6&&bounded.q[0]<=1&&bounded.q[1]>=1)
}
check(run({...input,M:{...input.M,response_error:[.05,.05]}}).reason==="calibration_overlap")

// For the nominal coefficients, the unscaled science power is 6 M - R.
for(const e of [0,.001,.002]){
  for(const m of [.09,.10]){
    const row={...input}
    for(const k of ["R","M","S"])row[k]={...row[k],error_mW:e}
    row.M.net_mW=m
    const {joint}=run(row)
    const d=6*m-.1
    check(Math.abs(joint.q[0]-(.44-e)/(d+7*e))<1e-12)
    check(Math.abs(joint.q[1]-(.44+e)/(d-7*e))<1e-12)
    for(const [x,y] of joint.vertices_mW){
      check(Math.abs(.1*(x+y)-.1)<=e+1e-12)
      check(Math.abs(.05*x+.15*y-m)<=e+1e-12)
    }
  }
}

const electron={...input}
for(const k of ["R","M","S"]){
  const {net_mW,error_mW,...ch}=input[k]
  electron[k]={...ch,window_s:[0,.01],counts:{raw_e:net_mW*10000+120,dark_e:120,
    raw_error_e:8,dark_error_e:2,limit_e:5000,gain_e_per_mJ:1e6}}
}
const calibrated=run(electron)
check(Math.abs(calibrated.calibrated.M.net_mW-.09)<1e-14)
check(Math.abs(calibrated.joint.q[0]-a.joint.q[0])<1e-12)
electron.S.counts.limit_e=4528
check(run(electron).reason==="saturation")
electron.S.counts.limit_e=5000
electron.M.counts.dark_error_e=4900
check(run(electron).reason==="saturation")

// Hidden 10% third line, R/M/S response equal to the two-line mean.
// A held-out channel either rejects the model or has a blind direction.
const hidden={...input,M:{...input.M,net_mW:.1},S:{...input.S,net_mW:.5}}
for(const [extra,reject] of [[.4,true],[.15,false]]){
  const witness={...input.M,response:[.2,.1],net_mW:.45*.2+.45*.1+.1*extra}
  const row=run({...hidden,witness})
  if(reject)check(row.reason==="witness_mismatch"&&row.witness.gap_mW>.02&&!row.q)
  else check(row.status==="bounded"&&row.witness.gap_mW===0)
}
