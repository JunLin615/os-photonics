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
