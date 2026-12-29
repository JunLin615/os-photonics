'use strict'
const solve=require('../os_photonics/deposition.cjs')
const q=require('../os_photonics/examples.cjs').deposition
const check=v=>{if(!v)throw Error('Growth history mismatch')}
const eq=(a,b)=>check(JSON.stringify(a)===JSON.stringify(b))
const base=solve(q)
eq(base.path.map(p=>p.tick),[75,150,225,300])
eq(base.path.at(-1).possible_ticks_nm,[[296,304]])
eq(solve({...q,frames:q.frames.slice(-1)}).path[0].possible_ticks_nm,[[146,154],[296,304],[446,454]])
const altered=JSON.parse(JSON.stringify(q))
altered.frames.at(-1).observations[1].value=.36
check(solve(altered).holdout_chi2>5000)
eq(solve(altered).path.map(p=>p.tick),base.path.map(p=>p.tick))
check(solve({...q,rate_nm_s:[1.001,1.002]}).status==='no_grid_path')
// Compare every retained thickness to exhaustive paths for three frames.
const frames=[.1,.3,.02].map((value,i)=>({time_s:i+1,observations:[
  {...q.frames[0].observations[0],id:String(i),value,sigma:.1}]}))
const trial=solve({...q,frames,max_tick:8,rate_nm_s:[0,60],quantum_nm:20,delta_chi2:2})
const paths=[]
for(let i=0;i<=3;i++)for(let j=i;j<=i+3;j++)for(let k=j;k<=Math.min(j+3,8);k++) {
  const ticks=[i,j,k]
  const score=ticks.reduce((s,t,l)=>{
    const v=Math.sin(Math.PI*t*20/150)**2
    return s+((9*v/(16+9*v)-frames[l].observations[0].value)/.1)**2
  },0)
  paths.push({ticks,score})
}
const best=Math.min(...paths.map(p=>p.score))
check(Math.abs(best-trial.chi2)<1e-10)
trial.path.forEach(({possible_ticks_nm:b},i)=>{
  for(let j=0;j<=8;j++)check(b.some(([l,h])=>l<=20*j&&20*j<=h)===
    paths.some(p=>p.score<=best+2&&p.ticks[i]===j))
})
