'use strict'
const solve=require('../os_photonics/feasible.cjs')
const film=require('../os_photonics/film.cjs')
const q=require('../os_photonics/examples.cjs').feasible
const check=x=>{if(!x)throw Error('Feasible cover regression')}
const a=solve(q)
check(a.status==='covered'&&a.predictions[0].bands.length===2&&a.predictions[0].overlap)
const [fit,held]=q.observations
const b=solve({...q,observations:[fit,{...held,value:.1}]})
check(!b.predictions[0].overlap&&JSON.stringify(a.boxes)===JSON.stringify(b.boxes))
const stopped=solve({...q,max_boxes:1})
check(stopped.status==='budget'&&stopped.boxes.length===1)
const impossible=solve({...q,observations:[{...fit,value:.9}]})
check(impossible.status==='excluded')
for(const n of [1.98,2,2.02]) for(const order of [1,2]) for(const f of [.995,1,1.005]) {
  const d=300*order/(n*f)
  check(a.boxes.some(({bounds:r})=>Object.entries({n,thickness_nm:d,witness_scale:f})
    .every(([k,x])=>r[k][0]<=x&&x<=r[k][1])))
}
for(const polarization of ['s','p']) for(const angle_deg of [0,48,57]) {
  const samples=[490,560].map(wavelength_nm=>({wavelength_nm,angle_deg,polarization,weight:1}))
  const R=samples.reduce((s,row)=>s+film({...row,substrate_n:1.52,
    layers:[{n:1.15,thickness_nm:73*.97}]}).R/2,0)
  const result=solve({...q,bounds:{n:[1,1.5],thickness_nm:[68,80],witness_scale:[.95,1]},
    specimens:[{...q.specimens[0],substrate_n:1.52}],
    observations:[{...fit,samples,value:R,abs_error:1e-7}]})
  check(result.boxes.some(({bounds:r})=>Object.entries({n:1.15,thickness_nm:73,witness_scale:.97})
    .every(([k,x])=>r[k][0]<=x&&x<=r[k][1])))
}
