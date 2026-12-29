"use strict"
const solve=require("../os_photonics/growth.cjs")
const examples=require("../os_photonics/examples.cjs")
const predict=require("../os_photonics/calibrate.cjs").weightedPower
const clone=x=>JSON.parse(JSON.stringify(x))
const check=x=>{if(!x)throw Error("growth profile")}
const q=clone(examples.growth)
const full=solve(q)
check(full.retained.length===1&&full.best_ticks.join()==="45,10")
check(full.histories[1].holdout_chi2<1e-12)
q.stages[1].frames[0].observations[2].value=.99
const disturbed=solve(q)
check(disturbed.histories[1].holdout_chi2>1&&disturbed.chi2===full.chi2)
q.stages[1].frames[0].observations.splice(1,1)
const ambiguous=solve(q)
check(ambiguous.retained.length===2&&ambiguous.predictions[0].range[1]-ambiguous.predictions[0].range[0]>.1)
// Exhaustively compare internal paths, including a nonoptimal first layer.
const [s,t]=q.stages
s.rate_nm_s=[.1,.3]
s.max_tick=6
s.frames.unshift({time_s:50,observations:[{...s.frames[0].observations[0],id:"early",value:.05}]})
q.delta_chi2=1e7
const out=solve(q)
check(out.retained.length===25)
function cost(layers,obs){
  return ((predict({...q.base,layers},obs)-obs.value)/obs.sigma)**2
}
const layer=(n,j)=>({n,thickness_nm:5*j})
for(const {ticks:[i,j],chi2} of out.retained){
  let best=Infinity
  for(let k=1;k<=3;k++)if(i-k>=1&&i-k<=3)
    best=Math.min(best,cost([layer(2,k)],s.frames[0].observations[0]))
  best+=cost([layer(2,i)],s.frames[1].observations[0])
  best+=cost([layer(1.45,j),layer(2,i)],t.frames[0].observations[0])
  check(Math.abs(best-chi2)<1e-8)
}
t.rate_nm_s=[.001,.002]
check(solve(q).status==="no_grid_path")
