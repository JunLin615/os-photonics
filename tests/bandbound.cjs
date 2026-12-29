'use strict'
const solve=require('../os_photonics/bandbound.cjs')
const input=require('../os_photonics/examples.cjs').bandbound
function check(ok) { if (!ok) throw Error('spectral bounds regression') }
for (const polarization of ['s','p']) {
  const base=solve({...input,angle_deg:0,polarization,stack:{substrate_n:1.5}})
  check(base.mean_T[0]<=0.96 && base.mean_T[1]>=0.96 && base.mean_T[1]-base.mean_T[0]<1e-10)
  const fine=solve({...input,polarization})
  check(fine.status==='bounded' && fine.intervals.some(i=>i.range_nm[0]===550))
  check(solve({...input,polarization,max_intervals:2}).status==='unresolved')
  for (const {range_nm:[a,b],min,max} of fine.intervals) {
    for (let j=0;j<=9;j++) {
      const w=a+(b-a)*j/9, n=2.1-0.002*Math.abs(w-550)
      const q=Math.sqrt(n*n-0.25), y0=Math.sqrt(0.75)
      const ratio=polarization==='s'?q/y0:n*n*y0/q
      const T=1/(1+((ratio-1/ratio)*Math.sin(2*Math.PI*115*q/w)/2)**2)
      check(min<=T+1e-12 && max>=T-1e-12)
    }
  }
}
for (const bad of [{range_nm:[499,550]},{max_intervals:1},
  {stack:{substrate_n:1,layers:[{n:[1.5,0.01],thickness_nm:20}]}}]) {
  let failed=false
  try { solve({...input,...bad}) } catch (e) { failed=e instanceof RangeError }
  check(failed)
}

// Power rises linearly while detector yield falls. The product times
// wavelength is cubic, with mean lambda-weighted density 550/3.
const receiver={power_W_nm:{source:'synthetic',rows:[[500,0],[550,1],[600,2]]},
  quantum_efficiency:{source:'synthetic',rows:[[500,1],[600,0]]}}
const flat=solve({...input,receiver,angle_deg:0,stack:{substrate_n:1.5}})
const expected=100*550e-9/(3*6.62607015e-34*299792458)
check(Math.abs(flat.incident_W-100)<1e-11)
check(Math.abs(flat.unfiltered_e_s/expected-1)<1e-12)
check(flat.transmitted_e_s.every(x=>Math.abs(x/expected-0.96)<1e-10))
for (const rows of [[[500,1.1],[600,0]],[[501,1],[600,0]],[[500,0],[600,0]]]) {
  let failed=false
  try { solve({...input,receiver:{...receiver,quantum_efficiency:{source:'s',rows}}}) }
  catch(e) { failed=e instanceof RangeError }
  check(failed)
}

const beam={"stack":{"layers":[{"n":1.6,"thickness_nm":415}],"substrate_n":1},"range_nm":[599.99,600.01],"method":"affine","layer_radius_nm":[0.5],"channels":[{"angle_deg":0,"weight":1,"polarization":"s"},{"angle_deg":60,"weight":1,"polarization":"s"}],"max_intervals":3}
const common=solve(beam)
check(common.independent_lower<.858&&common.mean_T[0]>.859&&common.channel_gain>.0016)
// Airy transmittance evaluated independently on the process grid.
function airy(theta,d,w){
  const x=theta*Math.PI/180,q=Math.sqrt(1.6**2-Math.sin(x)**2)
  const f=(q/Math.cos(x)-Math.cos(x)/q)**2/4
  return 1/(1+f*Math.sin(2*Math.PI*d*q/w)**2)
}
for(let j=-16;j<=16;j++){
  let mean=0
  for(let i=0;i<32;i++)for(const theta of [0,60])
    mean+=airy(theta,415+j/32,599.99+.02*(i+.5)/32)/64
  check(common.mean_T[0]<=mean&&mean<=common.mean_T[1])
}
const repeated=solve({...beam,channels:[beam.channels[0],beam.channels[0]]})
check(repeated.channel_gain===0)
const counted=solve({...beam,receiver:{...receiver,quantum_efficiency:{source:'flat',
  rows:[[500,.4],[610,.4]]},power_W_nm:{source:'flat',rows:[[500,1],[610,1]]}}})
check(Math.abs(counted.incident_W-.02)<1e-12)
check(Math.abs(counted.channels[1].incident_W-.01)<1e-12)
check(counted.transmitted_e_s[0]>counted.channels.reduce((s,r)=>s+r.transmitted_e_s[0],0))

const footprints=beam.channels.map((c,i)=>({...c,xy_mm:[i,0],radius_mm:.125}))
const spots=s=>solve({...beam,channels:footprints,layer_slope_nm_per_mm:[s]})
check(Math.abs(spots(0).channel_gain-common.channel_gain)<1e-13&&spots(.8).channel_gain===0)
const narrow=spots(.2)
check(narrow.mean_T[0]>.859&&spots(.4).mean_T[0]<.859)
check(Math.abs(narrow.channel_gain-.75*common.channel_gain)<1e-11)
// Linear perturbations at the far edges, separated by 1.25 mm.
for(let a=-8;a<=8;a++)for(let b=-8;b<=8;b++)if(Math.abs(a-b)<=4){
  const value=(airy(0,415+a/16,600)+airy(60,415+b/16,600))/2
  check(value>=narrow.mean_T[0]&&value<=narrow.mean_T[1])
}
const split=solve({...beam,channels:[...footprints,...footprints],layer_slope_nm_per_mm:[.2]})
check(Math.abs(split.channel_gain-narrow.channel_gain)<1e-13)
for(const param of [{channels:footprints},{layer_slope_nm_per_mm:[0]},
  {channels:footprints,layer_slope_nm_per_mm:[-.1]}]){
  let rejected=false
  try{solve({...beam,...param})}catch{rejected=true}
  check(rejected)
}

// Airy power with different spectral allocations of exactly half p.
const varying={"stack":{"substrate_n":1,"layers":[{"n":2,"thickness_nm":200}]},"method":"affine","range_nm":[500,800],"angle_deg":60,"p_measure_fraction":[0.5,0.5],"max_intervals":128,"tolerance":0.001}
const v=solve(varying)
function closed(w,pol){
  const q=Math.sqrt(4-.75),ratio=pol==='p'?2/q:q/.5
  const F=(ratio-1/ratio)**2/4
  return 1/(1+F*Math.sin(2*Math.PI*200*q/w)**2)
}
const pairs=Array.from({length:4096},(_,i)=>{
  const w=500+300*(i+.5)/4096
  return [closed(w,'s'),closed(w,'p')]
})
function half(values){
  return values.reduce((s,row,i)=>s+row[Number(i>=values.length/2)]/values.length,0)
}
const ordered=pairs.slice().sort((a,b)=>(a[1]-a[0])-(b[1]-b[0]))
for(const y of [half(pairs),half(pairs.reverse()),half(ordered),half(ordered.reverse())])
  check(v.mean_T[0]<=y&&v.mean_T[1]>=y)
check(v.constant_split_T[0]>.83&&v.mean_T[0]<.73&&v.mean_T[1]>.95)
const mix=solve({...varying,stack:{substrate_n:1.5},p_measure_fraction:[.2,.7]})
check(Math.abs(mix.extremal_fractions[0]-.2)<1e-10&&Math.abs(mix.extremal_fractions[1]-.7)<1e-10)
const weighted=solve({...varying,receiver,range_nm:[500,600],max_intervals:53})
check(weighted.transmitted_e_s.every((x,i)=>x===weighted.mean_T[i]*weighted.unfiltered_e_s))

for(const limits of [[.5,.5],[0,1],[.13,.27],[.9,1]]){
  const r=solve({...varying,p_measure_fraction:limits})
  const lo=Math.max(...r.split_support.map(([m,l])=>l+Math.min(m*limits[0],m*limits[1])))
  const hi=Math.min(...r.split_support.map(([m,l,h])=>h+Math.max(m*limits[0],m*limits[1])))
  check(lo<=r.mean_T[0]+1e-12&&r.mean_T[0]-lo<=1/32+1e-12)
  check(hi>=r.mean_T[1]-1e-12&&hi-r.mean_T[1]<=1/32+1e-12)
}

const planned=solve({...varying,p_probe_edges_nm:[575,650,725]})
const conditional=planned.windows.reduce((s,w)=>s+w.weight*w.if_local_fraction_T[0],0)
check(conditional>.805&&planned.mean_T[0]<.73)
const darkBand=solve({...varying,receiver:{...receiver,
  quantum_efficiency:{source:"synthetic",rows:[[500,0],[520,0],[600,1]]}},
  range_nm:[500,600],p_probe_edges_nm:[520,570]})
check(darkBand.windows.length===2&&darkBand.windows[0].range_nm[0]===520)
check(Math.abs(darkBand.windows.reduce((s,w)=>s+w.weight,0)-1)<1e-12)

const shaped={"stack":{"substrate_n":1,"layers":[{"n":2,"thickness_nm":150}]},"range_nm":[540,660],"response_weight":{"source":"synthetic","rows":[[540,0],[600,1],[660,0]]},"polarization":"s","method":"affine","max_intervals":128,"tolerance":0.000001}
const slit=solve(shaped)
check(slit.measure==="effective_response"&&slit.mean_T[0]>.99&&slit.mean_T[1]<.992)
check(Math.abs(slit.intervals.reduce((s,x)=>s+x.weight,0)-1)<1e-12)
for(const alt of [{receiver},{range_nm:[541,660]},
  {response_weight:{...shaped.response_weight,calibration:{tv:.01}}}]){
  let caught=false
  try{solve({...shaped,...alt})}catch{caught=true}
  check(caught)
}
