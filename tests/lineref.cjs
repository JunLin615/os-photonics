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
