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
