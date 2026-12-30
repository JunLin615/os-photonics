'use strict'
const solve=require('../os_photonics/anglebound.cjs')
const film=require('../os_photonics/film.cjs')
const input=require('../os_photonics/examples.cjs').anglebound
function check(ok) { if (!ok) throw Error('angular interval regression') }
// The round-trip phase at 33.3 degrees is 90 times 2 pi.
const q=Math.sqrt(16-Math.sin(33.3*Math.PI/180)**2)
check(Math.abs(input.stack.layers[0].thickness_nm*2*q/532-90)<1e-12)
const sample=solve({...input,max_depth:0})
check(sample.peak.value<0.76 && sample.status==='unresolved')
check(solve(input).status==='violation')
check(solve({...input,max_intervals:1}).unresolved===1)
for (const polarization of ['s','p']) {
  const stack={substrate_n:1.52,layers:[
    {n:2.3,thickness_nm:63},{n:1.42,thickness_nm:103},{n:1.9,thickness_nm:72}]}
  for (const quantity of ['R','T']) {
    const request={stack,wavelength_nm:532,range_deg:[0,72],quantity,polarization,limit:1}
    const {intervals}=solve(request)
    check(intervals[0].range_deg[0]===0 && intervals.at(-1).range_deg[1]===72)
    for (const {range_deg:[a,b],min,max} of intervals) {
      for (let j=1;j<14;j++) {
        const v=film({...stack,wavelength_nm:532,angle_deg:a+(b-a)*j/14,polarization})[quantity]
        check(v>=min-1e-12 && v<=max+1e-12)
      }
    }
  }
  // Fresnel p reflectance has an interior zero at Brewster incidence.
  const glass=solve({...input,polarization,stack:{substrate_n:1.5},range_deg:[50,60],
    quantity:'R',limit:0.2})
  check(glass.status==='bounded')
  if (polarization==='p') check(glass.intervals.some(i=>i.min===0))
}
for (const substrate_n of [[1.4,0.01],0.4]) {
  let rejected=false
  try { solve({...input,stack:{substrate_n}}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected)
}

// Hide the exact full-transmission peak inside the manufacturing interval.
const joint={...input,range_deg:[33.29,33.31],scale_range:[0.995,1.002]}
check(solve({...joint,max_depth:0}).status==='unresolved')
const tested=solve(joint)
check(tested.status==='violation' && tested.peak.scale>0.995 && tested.peak.scale<1.002)
const area=tested.intervals.reduce((total,{range_deg:[a,b],scale_range:[f,g]})=>
  total+(b-a)*(g-f),0)
check(Math.abs(area-0.02*0.007)<1e-14)
for (const scale_range of [[1,-1],[0,1],[1,0.5]]) {
  let rejected=false
  try { solve({...joint,scale_range}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected)
}

// A buried quarter-wave layer at the table knot reflects 36%.
// The centre and both endpoints alone would predict a matched film.
const varied={stack:{substrate_n:1,layers:[{thickness_nm:550/8,
  n:{source:'synthetic',samples:[[500,1,0],[540,1,0],[550,2,0],[600,1,0]]}}]},
  polarization:'s',wavelength_nm:540,range_deg:[0,0.1],quantity:'R',limit:0.1,max_depth:3}
check(solve(varied).status==='bounded')
const span=solve({...varied,wavelength_range_nm:[500,600]})
check(span.status==='unresolved' && span.intervals.every(i=>i.max>=0.36))
for (const wavelength_range_nm of [[505,530],[490,600]]) {
  let rejected=false
  try { solve({...varied,wavelength_range_nm}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected)
}

// Compare an additive thickness box to every corner of a short stack.
const pair={stack:{substrate_n:1.5,layers:[{n:1.9,thickness_nm:66},{n:1.3,thickness_nm:88}]},
  polarization:'p',wavelength_nm:532,range_deg:[20,21],limit:1,layer_radius_nm:[1,.5]}
for(const wavelength_range_nm of [[532,532],[531,533]]) {
  const box=solve({...pair,wavelength_range_nm})
  check(box.status==='bounded')
  for (const row of box.intervals) for(const x of [-1,1]) for(const z of [-.5,.5]) {
    const layers=pair.stack.layers.map((l,i)=>({...l,thickness_nm:l.thickness_nm+(i?z:x)}))
    for (const wavelength_nm of wavelength_range_nm) {
      const {T}=require('../os_photonics/film.cjs')({...pair.stack,layers,wavelength_nm,
        angle_deg:row.range_deg[0],polarization:'p'})
      check(T>=row.min && T<=row.max)
    }
  }
}
for(const layer_radius_nm of [[-1,1],[70,0],[1]]) {
  let rejected=false
  try {solve({...pair,layer_radius_nm})} catch(e) {rejected=e instanceof RangeError}
  check(rejected)
}

{
  const q={"method":"homogeneous","stack":{"incident_n":1.5,"substrate_n":1,"layers":[{"n":1,"thickness_nm":623.12},{"n":[1.6,0.0001],"thickness_nm":328.9436791166706}]},"quantity":"R","limit":0.24,"range_deg":[48.00135791032486,48.01135791032486],"wavelength_nm":600,"polarization":"s"}
  for(const thickness_nm of [623.12,643.12]){
    q.stack.layers[0].thickness_nm=thickness_nm
    const result=solve(q)
    check(result.status==='bounded'&&solve({...q,max_intervals:1}).status==='unresolved')
    for(const {min,max,range_deg:[a,b]} of result.intervals){
      const sample=film({...q.stack,wavelength_nm:600,polarization:'s',angle_deg:a+.31*(b-a)})
      check(min<=sample.R&&sample.R<=max&&max<q.limit)
    }
    const [a,b]=q.range_deg
    check(solve({...q,range_deg:[a,b+.005]}).status==='violation')
  }
}
