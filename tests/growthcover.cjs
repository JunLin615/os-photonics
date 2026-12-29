"use strict"
const solve=require("../os_photonics/growthcover.cjs")
const film=require("../os_photonics/film.cjs")
const q=require("../os_photonics/examples.cjs").growthcover
const check=v=>{if(!v)throw Error("growth cover")}
const contains=(boxes,x)=>boxes.some(b=>b.range_nm.every(([l,h],i)=>l<=x[i]&&x[i]<=h))
const one={...q,observations:q.observations.filter(o=>o.id!=="c")}
const a=solve(one),b=solve(q),c=solve({...q,max_boxes:3})
check(a.status==="covered"&&contains(a.boxes,[75,50])&&contains(a.boxes,[225,50]))
check(b.status==="covered"&&!contains(b.boxes,[75,50])&&contains(b.boxes,[225,50]))
check(!b.predictions[0].excluded&&b.predictions[1].range[0]>.95)
check(c.status==="budget"&&contains(c.boxes,[225,50]))
const wrong=solve({...q,observations:q.observations.map(o=>o.split==="holdout"?{...o,value:.9}:o)})
check(wrong.predictions[0].excluded&&JSON.stringify(wrong.boxes)===JSON.stringify(b.boxes))
check(solve({...q,observations:q.observations.map(o=>o.id==="a"?{...o,value:.8}:o)}).status==="excluded")
// Direct complex amplitudes vs affine power enclosure. Include unequal s,p
// weights, interior thicknesses and a common scale on a different substrate.
const probe={...q.observations.at(-1),samples:["s","p"].map((polarization,i)=>({
  polarization,angle_deg:42,wavelength_nm:530+5*i,weight:i+1}))}
const out=solve({...q,observations:[...q.observations.slice(0,-1),probe]})
const [lo,hi]=out.predictions.at(-1).range
for(const box of out.boxes)for(const t of [0,.5,1])for(const f of [.99,1,1.01]){
  const layers=box.range_nm.map(([a,b],i)=>({n:q.layers[i].n,thickness_nm:f*(a+t*(b-a))})).reverse()
  const value=probe.samples.reduce((s,r)=>s+r.weight*film({...r,layers,substrate_n:1.52}).T/3,0)
  check(lo<=value&&value<=hi)
}
