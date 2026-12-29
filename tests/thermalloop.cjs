"use strict"
const run=require("../os_photonics/thermalloop.cjs")
const q=require("../os_photonics/examples.cjs").thermalloop
const check=x=>{if(!x)throw Error("thermal branch")}
const exact=run(q)
check(exact.status==="sampled"&&exact.equilibria.length===3)
for(const [i,e] of exact.equilibria.entries()){
  const x=e.temperature_K-300
  check(Math.abs(x*(1+(2-.1*x)**2)-19.2)<1e-9)
  check(e.stability===(i===1?"unstable":"stable"))
  const slope=.0192*.2*(2-.1*x)/(1+(2-.1*x)**2)**2-.001
  check(Math.abs(e.slope_W_K-slope)<1e-7)
}
const z=run({...q,power_W:0})
check(z.status==="unresolved"&&z.equilibria[0].stability==="boundary")
// A strongly decreasing loss makes Picard unstable, even though the
// heat equation is stable. At +10 K choose k=2 and dk/dT=0.3.
const l={...q.stack.layers[0],n:[1,.5],dk_dK:.3}
const cold=run({...q,valid_K:[305,320],reference_K:305,power_W:.02,stack:{...q.stack,layers:[l]}})
check(cold.equilibria[0].stability==="stable"&&cold.equilibria[0].fixed_point_gain< -1)
const close=run({...q,intervals:4,power_W:.01853})
check(close.status==="grid_sensitive"||close.equilibria.length<3)
check(run({...q,intervals:256,power_W:.01853}).equilibria.length===3)

check(close.status==="grid_sensitive"&&close.missed_pairs.length===1)
check(close.coarse_K.length===1&&close.equilibria.length===1)
for(const list of [exact.folds,exact.coarse_folds]){
  check(list.length===2&&list[0].kind==="maximum"&&list[1].kind==="minimum")
  check(Math.abs(list[0].power_W-.020)<1e-12&&Math.abs(list[0].temperature_K-310)<1e-5)
  check(Math.abs(list[1].power_W-1/54)<1e-12&&Math.abs(list[1].temperature_K-300-50/3)<1e-5)
}
const tangent=run({...q,power_W:.020})
check(tangent.status==="unresolved"&&tangent.near_folds.length===1)
check(!tangent.missed_pairs.length)
const glass={...q.stack.layers[0],n:[1.5,0],dk_dK:0}
check(!run({...q,stack:{...q.stack,layers:[glass]}}).folds.length)
