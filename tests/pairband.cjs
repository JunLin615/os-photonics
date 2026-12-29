"use strict"
const solve=require("../os_photonics/pairband.cjs")
const film=require("../os_photonics/film.cjs")
const q=require("../os_photonics/examples.cjs").pairband
function check(x){if(!x)throw Error("periodic pair")}
function direct(t,wavelength_nm,angle_deg,h,l){
  const layers=Array.from({length:t.pairs*2},(_,i)=>{
    const n=i%2?t.low_n:t.high_n
    return {n,thickness_nm:t.design_nm*(i%2?l:h)/(4*n)}
  })
  return film({layers,incident_n:t.low_n,substrate_n:t.low_n,wavelength_nm,angle_deg,polarization:t.polarization}).T
}
for(const polarization of ["p","s"]){
  const t={...q,polarization}
  const r=solve(t)
  for(const b of r.bands)for(const a of [0,3,5])for(const w of b.range_nm)
    for(const h of q.high_scale)for(const l of q.low_scale){
      const T=direct(t,w,a,h,l)
      check(T>=b.T[0]&&T<=b.T[1])
    }
}
const brew=Math.atan(q.high_n/q.low_n)*180/Math.PI
const hit=solve({...q,range_deg:[brew-.1,brew+.1]})
check(hit.bands.every(b=>b.T[1]===1))
check(Math.abs(direct(q,532,brew,1,1)-1)<1e-9)
const deep=solve({...q,pairs:10000})
check(deep.bands[0].T.every(Number.isFinite))
const x=direct(q,532,10,.999,.999)
check(x>.35)

// Every sign combination, independent errors on all eight layers.
for(const polarization of ["s","p"]){
  const t={...q,polarization,pairs:4,range_deg:[3,3],high_scale:[1,1],low_scale:[1,1],
    bands_nm:[532,550,640].map(v=>[v,v]),layer_radius_nm:.05}
  const results=solve(t)
  for(const b of results.bands){
    const wavelength_nm=b.range_nm[0]
    const ideal=direct(t,wavelength_nm,3,1,1)
    const g=Math.acosh(Math.max(1,Math.abs((b.half_trace[0]+b.half_trace[1])/2)))
    for(let mask=0;mask<256;mask++){
      const layers=Array.from({length:8},(_,i)=>{
        const n=i%2?t.low_n:t.high_n
        return {n,thickness_nm:532/(4*n)+((mask>>i)&1?.05:-.05)}
      })
      const T=film({incident_n:t.low_n,substrate_n:t.low_n,polarization,
        layers,wavelength_nm,angle_deg:3}).T
      check(T>=b.T[0]&&T<=b.T[1])
      const shift=Math.abs(Math.sqrt(1/T-1)-Math.sqrt(1/ideal-1))
      check(shift<=b.scaled_error*Math.exp(4*g)+1e-9)
    }
  }
}
const budget=solve({...q,pairs:10000,layer_radius_nm:20})
check(budget.bands.every(b=>b.T[0]===0&&b.T[1]===1))
