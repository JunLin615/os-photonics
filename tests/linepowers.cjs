"use strict"
const run=require("../os_photonics/linepowers.cjs")
const q=require("../os_photonics/examples.cjs").linepowers
const [a,b]=q.observations
function check(x){if(!x)throw Error("line power region")}
const base=run(q)
check(base.powers_mW[1][0]>.011&&base.powers_mW[1][1]<.049)
const drift=run({...q,observations:[a,{...b,gain:[.95,1.05]}]})
check(drift.zero_allowed[1])
// Construct a single-line witness with nominal coefficients.
for(const [row,gain] of [[a,1],[b,1.05]]){
  check(Math.abs(1.01*row.response[0]*gain-row.net_mW)<row.error_mW)
}
const exact=[a,b].map(r=>({...r,response_error:[0,0],error_mW:1e-8}))
const [[u,v],[s,t]]=exact.map(r=>r.response)
const det=u*t-v*s
const result=run({...q,observations:exact})
for(const [i,rad] of [(t+v)*1e-8/det,(u+s)*1e-8/det].entries()){
  const truth=[1,.03][i]
  for(let j=0;j<2;j++)check(Math.abs(result.powers_mW[i][j]-truth-(2*j-1)*rad)<1e-12)
}
check(run({...q,observations:[a,a]}).zero_allowed.every(Boolean))
check(run({...q,observations:[a,b,{...a,net_mW:.5}]}).status==="unresolved")
check(run({...q,fixed_mix:false}).reason==="source_model")
check(run({...q,observations:[a,{...b,saturated:true}]}).reason==="saturation")
