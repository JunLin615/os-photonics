"use strict"
const solve=require("../os_photonics/growthcover.cjs")
const film=require("../os_photonics/film.cjs")
const check=x=>{if(!x)throw Error("absorbing growth")}
const q={"task":"growthcover","method":"taylor","layers":[{"n":[2,0.03],"range_nm":[20,190]}],"source":"synthetic","kind":"synthetic","instrument":"ideal","witness":{"substrate_n":1},"product":{"substrate_n":1.52,"scale_range":[0.99,1.01]},"resolution_nm":0.125,"max_boxes":512,"observations":[{"id":"o0","stage":1,"specimen":"witness","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":600}],"split":"fit","quantity":"T","value":0.7199570286552038,"abs_error":0.001},{"id":"o1","stage":1,"specimen":"witness","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":600}],"split":"fit","quantity":"R","value":0.2243111761178372,"abs_error":0.001},{"id":"o2","stage":1,"specimen":"witness","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":530}],"split":"holdout","quantity":"A","value":0.07353334314172477,"abs_error":0.001},{"id":"o3","stage":1,"specimen":"product","samples":[{"weight":1,"angle_deg":0,"polarization":"s","wavelength_nm":600}],"split":"probe","quantity":"A"}]}
const all=solve(q)
const limited=solve({...q,observations:q.observations.filter(o=>o.quantity!=="R")})
const covers=(r,d)=>r.boxes.some(({range_nm:[[l,h]]})=>l<=d&&d<=h)
check(covers(all,110)&&!covers(all,42.8)&&!covers(all,182.8))
check(covers(limited,42.8)&&covers(limited,182.8))
const holdout=solve({...q,observations:q.observations.map(o=>o.split==="holdout"?{...o,value:0}:o)})
check(holdout.predictions[0].excluded&&JSON.stringify(holdout.boxes)===JSON.stringify(all.boxes))
// Three coordinates, reverse physical order, dispersive table and shared scale.
const layers=[...q.layers,{n:1.4,range_nm:[60,61]},
  {n:{source:"example",samples:[[500,1.7,.02],[650,2,.03]]},range_nm:[50,51]}]
const samples=["s","p"].map((polarization,i)=>({angle_deg:38,wavelength_nm:560+10*i,polarization,weight:1}))
const probes=["A","R","T"].map(quantity=>({id:quantity,quantity,stage:3,samples,split:"probe",specimen:"product"}))
const trial=solve({...q,layers,observations:[...q.observations.slice(0,2),...probes],max_boxes:96})
for(const scale of [.99,1,1.01])for(let j=0;j<4;j++){
  const actual=layers.map((l,i)=>({n:l.n,thickness_nm:scale*(i===0?110:l.range_nm[(j>>(i-1))&1])})).reverse()
  for(const {id,range:[l,h]} of trial.predictions){
    const v=samples.reduce((s,r)=>s+.5*film({...r,layers:actual,substrate_n:1.52})[id],0)
    check(l<=v&&v<=h)
  }
}

const unknown={...q,layers:[{...q.layers[0],n:2}],
  extinction:{stage:1,range:[0,.1],resolution:.0002},max_boxes:8192}
const many=solve(unknown)
const extra={...q.observations[2],quantity:"T",id:"blue",value:.808125252369361,split:"fit"}
const few=solve({...unknown,observations:[...unknown.observations,extra]})
const contains=(r,d,k)=>r.boxes.some(({range_nm:[[l,h]],k_range:[a,b]})=>l<=d&&d<=h&&a<=k&&k<=b)
for(const [d,k] of [[40,.0541],[110,.03],[190,.0144]]){
  check(contains(many,d,k)&&contains(few,d,k)===(d===110))
}
check(few.boxes.every(b=>b.range_nm[0][0]>109&&b.range_nm[0][1]<111))
check(!few.predictions[0].excluded)
for(const bad of [{method:"reflection"},{extinction:{...unknown.extinction,range:[-.1,.1]}},
    {layers:q.layers},{extinction:{...unknown.extinction,stage:2}}]){
  let error=false
  try{solve({...unknown,...bad})}catch{error=true}
  check(error)
}
// The absorbing layer is now underneath two other films.
// Endpoints before its deposition must remain independent of k.
const stack=[{n:1.35,range_nm:[31,31]}, {n:2,range_nm:[110,110]}, ...layers.slice(1)]
const later=solve({...unknown,layers:stack,extinction:{stage:2,range:[.029,.031],resolution:.001},
  observations:[{...q.observations[0],value:.5,abs_error:.5},...probes.map(p=>({...p,stage:4}))]})
for(const k of [.029,.031])for(const scale of [.99,1.01]){
  const actual=stack.map((l,i)=>({n:i===1?[2,k]:l.n,thickness_nm:scale*l.range_nm[i%2]})).reverse()
  for(const {id,range:[l,h]} of later.predictions){
    const v=samples.reduce((s,r)=>s+.5*film({...r,layers:actual,substrate_n:1.52})[id],0)
    check(l<=v&&v<=h)
  }
}

// These two identical physical channels cannot share a gain at distinct readings.
const pair=[.98,1.02].map((g,i)=>({...q.observations[0],id:"gain"+i,
  value:g*q.observations[0].value,apply_gain:true}))
const monitor={...q,layers:[{n:[2,.03],range_nm:[110,110]}],gain_range:[.97,1.03]}
for(const o of pair)check(solve({...monitor,observations:[o]}).boxes.length===1)
check(solve({...monitor,observations:pair}).status==="excluded")
const conditional=solve({...monitor,observations:[pair[0],{...pair[1],split:"holdout"},
  {...q.observations[0],split:"probe"}]})
check(conditional.predictions[0].excluded&&conditional.predictions[1].range[0]>.719)
const unity={...monitor,layers:[{n:1,range_nm:[1,1]}],gain_range:[1.02,1.03]}
const read=solve({...unity,observations:[{...pair[0],value:1.025,abs_error:.01},
  {...pair[1],split:"probe"}]})
check(read.predictions[0].range[0]>1.019)

// A film matched to the incident medium leaves the substrate signal invariant.
// Include refraction angle and a non-unit incident index in this cancellation.
for(const pol of ["s","p"])for(const d of [0,125,1000]){
  const medium={incident_n:1.25,substrate_n:1.65}
  const sample={weight:1,wavelength_nm:600,angle_deg:43,polarization:pol}
  const [r,i]=film({...sample,...medium,layers:[]}).r
  const frames=[0,Math.PI/2,Math.PI].map(phase_rad=>({...q.observations[0],samples:[sample],
    id:"f"+phase_rad,quantity:"fringe",phase_rad,reference_plane:"substrate",
    value:((r+Math.cos(phase_rad))**2+(i+Math.sin(phase_rad))**2)/4,abs_error:1e-7}))
  const test={...q,layers:[{n:1.25,range_nm:[d,d]}],witness:medium,observations:frames}
  check(solve(test).status==="covered")
  let threw=false
  try{solve({...test,observations:[{...frames[0],reference_plane:"moving"}]})}catch{threw=true}
  check(threw)
}

const ref={source:"synthetic",clock:"common",frame:"normal vacuum",positive:"away",window_s:[0,1],
  interpolation:"linear",history_s_nm:[[0,75],[1,75]]}
const fixed={...q,layers:[{n:[2,.03],range_nm:[110,110]}]}
const reference={...q.observations[0],quantity:"fringe",phase_rad:0,reference_plane:"substrate",
  reference_motion:ref,value:.5413587442391571,abs_error:1e-7}
check(solve({...fixed,observations:[reference]}).status==="covered")
const bounded={...ref,interpolation:"bounded_acceleration",
  motion_bound:{source:"synthetic",sample_error_nm:1,acceleration_nm_s2:0}}
const moved={...reference,reference_motion:bounded}
check(solve({...fixed,observations:[moved]}).status==="possible")
for(const bad of [{window_s:[0,2]},{interpolation:"unknown"},{clock_offset:[0,.1]}]){
  let threw=false
  try{solve({...fixed,observations:[{...reference,reference_motion:{...ref,...bad}}]})}catch{threw=true}
  check(threw)
}
