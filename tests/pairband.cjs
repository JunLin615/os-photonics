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
