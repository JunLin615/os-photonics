'use strict'
const solve=require('../os_photonics/crystalheat.cjs')
const q=require('../os_photonics/examples.cjs').crystalheat
const check=ok=>{if(!ok)throw Error('Crystal heat mismatch')}
const a=solve(q).volume
check(a.status==='mapped')
const shifted=JSON.parse(JSON.stringify(q))
shifted.orders[1].jones[0]=[0,1]
const b=solve(shifted).volume
check(Math.abs(b.total_W/a.total_W-1)<1e-10)
a.power_W.forEach((p,i)=>check(Math.abs(p-b.power_W[i+(i%16<2?14:-2)])<1e-16))
const s=[[0,0],[1,0]]
const iso={...q,orders:q.orders.map(o=>({...o,jones:s})),
  stack:{substrate_n:1.52,layers:[{axis:[1,0,0],n_o:[1.5,.01],n_e:[1.5,.01],thickness_nm:140}]}}
const c=solve(iso).volume
for(let z=0;z<8;z++){
  const row=c.power_W.slice(16*z,16*z+16)
  const mean=row.reduce((a,b)=>a+b,0)/16,h=Math.PI/8
  row.forEach((p,j)=>check(Math.abs(p/mean-1-Math.cos((2*j+1)*h)*Math.sin(h)/h)<1e-10))
}
const fine=solve({...q,intervals:32})
check(Math.abs(fine.layers[0].volume_error)<2e-8)
const failed=solve({...q,volume:{...q.volume,loss_atol:1e-10}})
check(failed.volume.grid===null)

const ports=require('../os_photonics/crystalports.cjs')
const load={"task":"crystalheat","stack":{"substrate_n":1,"layers":[{"bias_axis":[0,0,1],"n_plus":[1.6,0.01],"n_minus":[1.5,0.04],"n_parallel":1.55,"thickness_nm":425}]},"wavelength_nm":600,"period_nm":1200,"source":"synthetic crystal","orders":[{"m":0,"normal_W_m2":100000000,"jones":[[1,0],[0,0]]}],"volume":{"shape":[16,8],"length_y_m":0.00001,"center_m":[0,0,0],"loss_atol":0.00001},"intervals":64}
for(const gap of [0,75,150,225]){
  const h=solve({...load,mirror_gap_nm:gap})
  const r=ports({...load.stack,wavelength_nm:600,source:load.source,mirror_gap_nm:gap})
  check(Math.abs(h.rays[0].T)<1e-12&&h.volume.status==='mapped')
  check(Math.abs(h.layers[0].volume_A-r.return_port.component_deficits_W_m[0])<5e-7)
}
const oblique=solve({...q,mirror_gap_nm:120,intervals:64})
check(oblique.volume.status==='mapped')
for(const [i,ray] of oblique.rays.entries()){
  const r=ports({...q.stack,wavelength_nm:q.wavelength_nm,angle_deg:ray.angle_deg,
    source:q.source,mirror_gap_nm:120})
  const R=r.return_port.S.reduce((s,row)=>s+Math.hypot(...row[1-i])**2,0)
  check(Math.abs(ray.R-R)<1e-10)
}
