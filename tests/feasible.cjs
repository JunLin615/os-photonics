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

const probeCase={"source":"synthetic deposition","bounds":{"n":[1.98,2.02],"thickness_nm":[100,500],"witness_scale":[0.995,1.005],"offset_nm":[-1,1]},"resolution":{"n":0.006,"thickness_nm":0.6,"witness_scale":0.003,"offset_nm":0.55},"specimens":[{"id":"w","source":"air witness","witness":true,"substrate_n":1},{"id":"p","source":"product","witness":false,"substrate_n":1}],"observations":[{"id":"r0","split":"fit","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"w","quantity":"R","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":600}],"value":0,"abs_error":0.001},{"id":"r1","split":"holdout","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"p","quantity":"R","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":400}],"value":0.36,"abs_error":0.001},{"id":"p400","split":"probe","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"p","quantity":"R","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":398},{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":400},{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":402}],"abs_error":0.01},{"id":"p900","split":"probe","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"p","quantity":"R","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":898},{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":900},{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":902}],"abs_error":0.01},{"id":"p600","split":"probe","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"p","quantity":"R","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":598},{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":600},{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":602}],"abs_error":0.01}],"plan":{"count":2},"max_boxes":16384}
const plan=solve(probeCase).design
check(plan.status==='separated'&&plan.groups.length===3&&plan.groups.every(g=>g.inside))
check(plan.selected.join(',')==='p400,p900'&&plan.margin>.25)
probeCase.plan.count=1
check(solve(probeCase).design.selected===null)
probeCase.plan.count=2
probeCase.observations[1].value=.14
check(JSON.stringify(plan)===JSON.stringify(solve(probeCase).design))
probeCase.max_boxes=5
check(solve(probeCase).design.status==='no_separated_components')

// Exercise joint calibrated incidence and wavelength boxes against
// direct field recursion, including p admittance extrema and signed angles.
for(const pol of ["s","p"])for(const theta of [-54,0,54]){
  const bounds={n:[1.12,1.3],thickness_nm:[100,110],witness_scale:[.98,1.01],
    offset_nm:[-2,1],angle_offset_deg:[-3,4]}
  const resolution=Object.fromEntries(Object.keys(bounds).map(k=>[k,100]))
  const data={...q.observations[0],value:.5,abs_error:.5,
    samples:[{angle_deg:theta,wavelength_nm:600,weight:1,polarization:pol}]}
  const spec={...q.specimens[0],substrate_n:1.55}
  const result=solve({...q,specimens:[spec],bounds,resolution,
    observations:[data,{...data,id:"independent",split:"probe"}]})
  const [l,h]=result.predictions[0].bands[0]
  for(const n of [1.12,1.16,1.3])for(const d of [98,105,111.1])
    for(const w of [598,601])for(const off of [-3,0,4]){
      const r=film({polarization:pol,angle_deg:theta+off,wavelength_nm:w,
        substrate_n:1.55,layers:[{n,thickness_nm:d}]}).R
      check(r>=l&&r<=h)
    }
}

// Full lost motion is shared by the stage, not the sign of incidence.
const reversal={"task":"feasible","source":"synthetic deposition","bounds":{"n":[2,2],"thickness_nm":[178,182],"witness_scale":[1,1],"angle_offset_deg":[-0.5,0.5],"backlash_deg":[0,0.6]},"resolution":{"n":0.01,"thickness_nm":0.02,"witness_scale":0.01,"angle_offset_deg":0.005,"backlash_deg":0.01},"specimens":[{"id":"w","source":"air witness","witness":true,"substrate_n":1},{"id":"p","source":"product","witness":false,"substrate_n":1}],"observations":[{"id":"0","split":"fit","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"w","quantity":"R","samples":[{"angle_deg":55,"wavelength_nm":532,"polarization":"s","weight":1,"approach":1}],"value":0.4826892538331016,"abs_error":0.0001},{"id":"1","split":"fit","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"w","quantity":"R","samples":[{"angle_deg":-55,"wavelength_nm":532,"polarization":"s","weight":1,"approach":1}],"value":0.48016280245112,"abs_error":0.0001},{"id":"2","split":"fit","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"w","quantity":"R","samples":[{"angle_deg":55,"wavelength_nm":532,"polarization":"s","weight":1,"approach":-1}],"value":0.485253519304534,"abs_error":0.0001},{"id":"3","split":"fit","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"w","quantity":"R","samples":[{"angle_deg":-55,"wavelength_nm":532,"polarization":"s","weight":1,"approach":-1}],"value":0.4776734656665626,"abs_error":0.0001},{"id":"4","split":"holdout","kind":"synthetic","source":"Airy","instrument":"ideal","specimen":"w","quantity":"R","samples":[{"angle_deg":40,"wavelength_nm":532,"polarization":"s","weight":1,"approach":-1}],"value":0.3921611384879384,"abs_error":0.0001}],"max_boxes":16384}
const reversed=solve(reversal)
check(reversed.predictions[0].overlap&&reversed.boxes.some(({bounds:b})=>
  [["angle_offset_deg",.3],["backlash_deg",.3],["thickness_nm",180]].every(
    ([k,x])=>b[k][0]<=x&&x<=b[k][1])))
for(const bad of [undefined,0,2,"1"]){
  const obs=JSON.parse(JSON.stringify(reversal))
  obs.observations.at(-1).samples[0].approach=bad
  let rejected=false
  try{solve(obs)}catch(e){rejected=e instanceof RangeError}
  check(rejected)
}
for(const gap of [[-.01,.3],[0,0]]){
  const obs=JSON.parse(JSON.stringify(reversal))
  obs.bounds.backlash_deg=gap
  if(!gap[1])delete obs.bounds.angle_offset_deg
  let rejected=false
  try{solve(obs)}catch(e){rejected=e instanceof RangeError}
  check(rejected)
}
