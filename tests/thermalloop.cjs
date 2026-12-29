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

// Independent time of flight from separation of variables.
const critical={...q,power_W:.01999}
const low=run(critical).equilibria[0]
const start=low.temperature_K-.01
function trajectory(steps){
  const hold={steps,initial_K:start,duration_s:5,atol_K:1e-5}
  const t=run({...critical,hold}).transient
  const end=t.history.at(-1).temperature_K
  check(low.temperature_K-end>.0085&&low.temperature_K-end<.0086)
  const dx=(end-start)/512
  let elapsed=0
  for(let i=0;i<512;i++){
    const x=start-300+(i+.5)*dx
    elapsed+=dx/(19.99/(1+(2-.1*x)**2)-x)
  }
  return {error:Math.abs(elapsed-5),t}
}
const a=trajectory(40),d=trajectory(80)
check(d.t.status==="sampled"&&d.error<.001&&d.error*3<a.error)
check(Math.abs(d.t.residual_J)*3<Math.abs(a.t.residual_J))
const hold={steps:80,initial_K:310,duration_s:5,atol_K:.01}
const cooling=run({...q,power_W:0,hold}).transient.history.at(-1)
check(Math.abs(cooling.temperature_K-300-10*Math.exp(-5))<1e-10)
let rejected=false
try{run({...q,power_W:1,hold})}catch(e){rejected=/leaves valid_K/.test(e.message)}
check(rejected)

// At the off-grid knot F=0 and F stays positive on both sides.
// A centered slope would suggest stability despite escape on the right.
const corner={"task":"thermalloop","source":"synthetic opaque absorber","stack":{"wavelength_nm":532,"polarization":"s","substrate_n":1,"layers":[{"thermal_index":{"kind":"synthetic","source":"corner","planes":[{"temperature_K":300,"material":[1,2]},{"temperature_K":310,"material":[1,2]},{"temperature_K":314,"material":[1,0.6]}]},"thickness_nm":1000000,"expansion_per_K":0}]},"reference_K":300,"valid_K":[300,314],"bath_K":300,"conductance_W_K":0.001,"capacity_J_K":0.001,"power_W":0.02,"intervals":32,"margin_W_K":1e-7}
for(const intervals of [31,32,128]){
  const trial=run({...corner,intervals})
  const [e]=trial.equilibria
  check(trial.status==="unresolved"&&trial.equilibria.length===1&&e.stability==="one_sided")
  check(e.temperature_K===310&&e.linear_time_s===null)
  const [left,right]=e.side_slopes_W_K
  check(Math.abs(left+.001)<1e-12&&Math.abs(right-.00075)<.00001)
  check(!trial.scan.some(x=>x.temperature_K===310))
}

// Identical equilibrium power and temperature, opposite response slopes.
const two={"task":"thermalloop","source":"synthetic opaque absorber","stack":{"polarization":"s","substrate_n":1,"layers":[{"thermal_index":{"source":"opposite slopes","kind":"synthetic","planes":[{"temperature_K":305,"material":{"source":"synthetic","samples":[[532,1,3.75],[633,1,0.25]]}},{"temperature_K":315,"material":{"source":"synthetic","samples":[[532,1,0.25],[633,1,3.75]]}}]},"thickness_nm":1000000,"expansion_per_K":0}]},"reference_K":310,"valid_K":[305,315],"bath_K":300,"conductance_W_K":0.001,"capacity_J_K":0.001,"power_W":0.02,"intervals":32,"margin_W_K":1e-7,"lines":[[532,0.5],[633,0.5]]}
for(const [lines,expected] of [[two.lines,-.001],[[[532,1]],.00075],[[[633,1]],-.00275]]){
  const r=run({...two,lines,hold:{initial_K:310.01,duration_s:1,steps:64,atol_K:1e-5}})
  const [e]=r.equilibria
  check(e.temperature_K===310&&Math.abs(e.slope_W_K-expected)<1e-9)
  check(Math.abs(e.lines.reduce((s,l)=>s+l.absorbed_W,0)-.01)<1e-12)
  const final=r.transient.history.at(-1)
  check(r.transient.status==="sampled"&&(final.temperature_K-310.01)*expected>0)
  for(const row of final.lines){
    const k=2+(row.wavelength_nm===532?-.35:.35)*(final.temperature_K-310)
    check(Math.abs(row.A-4/(4+k*k))<1e-12)
  }
}
