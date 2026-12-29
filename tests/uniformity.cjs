"use strict"
const run=require("../os_photonics/uniformity.cjs")
const q=require("../os_photonics/examples.cjs").uniformity
const check=x=>{if(!x)throw Error("uniformity")}
const has=(ranges,v)=>ranges.some(([l,h])=>l<=v&&v<=h)
const a=run(q),b=run({...q,bins:1024})
check(a.status==="possible"&&a.sites[1].local.length===2&&!has(a.sites[1].scale,.5))
check(run({...q,passes:1}).status==="budget")
const relaxed=run({...q,slope_per_mm:.12})
check(has(relaxed.sites[1].scale,.5))
// Direct single-film Airy law, all scales reachable within 6 mm.
const R=(scale,w)=>{
  const f=.5625*Math.sin(2*Math.PI*300*scale/w)**2
  return f/(1+f)
}
for(const v of [a,b]){
  const [l,h]=v.sites[2].predictions[0].range
  for(let i=-12;i<=12;i++){
    const value=R(1.5+i*.001,532)
    check(l<=value&&value<=h)
  }
}
const copy=JSON.parse(JSON.stringify(q))
const d=copy.sites[2].readings[0]
Object.assign(d,{split:"holdout",value:0})
const held=run(copy)
check(held.sites[2].predictions[0].excluded)
check(JSON.stringify(held.sites.map(s=>s.scale))===JSON.stringify(a.sites.map(s=>s.scale)))
d.split="fit"
check(run(copy).status==="excluded")
// A broad footprint can contain a low-reflection point well away from
// its center. Do not exclude using a point-reading approximation.
d.radius_mm=600
check(run(copy).status==="possible")
