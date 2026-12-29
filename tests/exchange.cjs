'use strict'
const refine=require('../os_photonics/refine.cjs')
const film=require('../os_photonics/film.cjs')
const q={"task":"refine","source":"synthetic","stack":{"substrate_n":1.5,"layers":[{"n":2.1,"thickness_nm":64,"bounds_nm":[45,125]},{"n":1.4,"thickness_nm":104,"bounds_nm":[45,125]},{"n":2.1,"thickness_nm":72,"bounds_nm":[45,125]},{"n":1.4,"thickness_nm":92,"bounds_nm":[45,125]}]},"targets":[{"id":"mirror","quantity":"R","direction":"max","weight":1,"limit":0.2,"reduction":"mean","samples":[{"wavelength_nm":410,"weight":1,"polarization":"s","angle_deg":30},{"wavelength_nm":532,"weight":1,"polarization":"s","angle_deg":30},{"wavelength_nm":660,"weight":1,"polarization":"s","angle_deg":30}]},{"id":"signal","quantity":"R","direction":"min","weight":1,"limit":0.18,"reduction":"mean","samples":[{"wavelength_nm":780,"weight":1,"polarization":"s","angle_deg":30}]}],"quantum_nm":0.25,"max_evaluations":40,"exchange":{"layer_radius_nm":[4,4,4,4],"corner_audit":true}}
const check=ok=>{if(!ok)throw Error('Process challenge regression')}
const a=refine(q)
check(a.scenarios.length===16&&a.history.length===2)
check(a.history[0].added.delta_nm.join(',')==='4,-4,-4,-4')
check(a.selected===2&&a.scores[2]-a.scores[1]>.005)
let worst=Infinity
for(let mask=0;mask<16;mask++) {
  const layers=a.stack.layers.map((l,i)=>({...l,thickness_nm:l.thickness_nm+(mask>>i&1?4:-4)}))
  for(const t of q.targets) {
    const rows=t.samples.map(s=>film({...a.stack,layers,...s}).R)
    const mean=rows.reduce((s,v)=>s+v,0)/rows.length
    worst=Math.min(worst,(t.direction==='max'?1:-1)*(mean-t.limit))
  }
}
check(Math.abs(worst-a.training.binding.score)<1e-12)
const holdout=refine({...q,holdout_targets:[{...q.targets[1],limit:.001}]})
check(!holdout.holdout.meets_limits&&JSON.stringify(a.history)===JSON.stringify(holdout.history))
const one=refine({...q,exchange:{...q.exchange,rounds:1}})
check(one.status==='round_limit')
