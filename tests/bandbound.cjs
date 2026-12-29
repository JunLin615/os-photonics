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
