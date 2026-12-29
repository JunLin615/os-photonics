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
check(spots(0).channel_gain===common.channel_gain&&spots(.8).channel_gain===0)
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
