"use strict"
const solve=require("../os_photonics/slitbound.cjs")
const film=require("../os_photonics/film.cjs")
const check=v=>{if(!v)throw Error("dispersive slit inference")}
const source="synthetic absorption edge"
const n={source,samples:[[500,2,.01],[595,2,.01],[605,2,.12],[700,2,.12]]}
const stack={layers:[{n,thickness_nm:150}],substrate_n:1}
function signal(D,W,center){
  let sum=0
  for(let i=0;i<512;i++){
    const x=(i+.5)/256-1
    sum+=(1-Math.abs(x))*film({layers:[{n,thickness_nm:150*D}],substrate_n:1,
      wavelength_nm:(center+4*x)*W,angle_deg:0,polarization:"s"}).T
  }
  return sum/256
}
const profile=c=>({source,rows:[[c-4,0],[c,1],[c+4,0]]})
const probe={...profile(550),axis:"absolute"}
const scale_cover={source,stack,thickness_scale:[.99,1.01],wavelength_scale:[.99,1.01],
  cells:4,wavelength_cells:16,max_intervals:24,probe}
const D=1.0054,W=1.0054
const q={source,kind:"synthetic",specimen:"A",instrument:"B",angle_deg:0,polarization:"s",
  readings:[{id:"edge",T:signal(D,W,600),abs_error_T:.0001,response:profile(600)}],
  target:profile(550),scale_cover}
const r=solve(q).cover

const inside=([a,b],x)=>a<=x&&x<=b
const truth=r.regions.find(x=>inside(x.thickness_scale,D)&&inside(x.wavelength_scale,W))
check(truth&&inside(truth.probe_T,signal(D,1,550)))
check(r.regions.every(x=>x.wavelength_scale[0]>1))
check(r.excluded.length+r.regions.length===64)
for(const box of r.excluded.filter((_,i)=>i%11===0)){
  for(const d of box.thickness_scale)for(const w of box.wavelength_scale)
    check(inside(box.mean_T,signal(d,w,600)))
}
for(const request of [{...scale_cover,wavelength_cells:0},
  {...scale_cover,wavelength_scale:[.8,1.01]},{...scale_cover,wavelength_cells:undefined}]){
  let failed=false
  try{solve({...q,scale_cover:request})}catch{failed=true}
  check(failed)
}
