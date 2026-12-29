'use strict'
const run = require('../os_photonics/spectralports.cjs')
const input = {stack:{substrate_n:1,layers:[{n:1,thickness_nm:1200}]},
  source:'synthetic air path',angle_deg:0,polarization:'s',wavelengths_nm:[400,600],
  atol:0.002,max_step_nm:25,max_depth:8}
function check(ok) { if (!ok) throw Error('unexpected coherent table result') }
// Transmission power is exactly one and both endpoint phases are zero.
// The interior at 480 nm has the opposite sign.
const coarse = run({...input,max_depth:0})
check(coarse.unresolved_intervals===1)
check(run({table:coarse,wavelength_nm:480}).status==='unresolved')
check(run({table:coarse,wavelength_nm:600}).status==='exact_node')
const table = JSON.parse(JSON.stringify(run(input)))
check(table.unresolved_intervals===0 && table.reference_planes_nm[1]===1200)
for (let i=0;i<31;i++) {
  const w = 402.4+i*6.45
  const r = run({table,wavelength_nm:w,incident:[[0,1],[1,0]]})
  const phase = 2*Math.PI*1200/w
  check(Math.hypot(r.outgoing[0][0]-Math.cos(phase),r.outgoing[0][1]-Math.sin(phase))<input.atol)
  check(Math.hypot(r.outgoing[1][0]+Math.sin(phase),r.outgoing[1][1]-Math.cos(phase))<input.atol)
  check(r.missing_W_m>=-1e-12 && r.missing_W_m<0.01)
}
check(run({table,wavelength_nm:480}).S[1][0][0]<-0.998)
check(run({table,wavelength_nm:601}).status==='outside')
for (const bad of [{table,wavelength_nm:480,angle_deg:10},
  {table:{...table,schema:'os-photonics/power/2'},wavelength_nm:480},
  {...input,stack:{substrate_n:0.8},angle_deg:70}]) {
  let rejected=false
  try { run(bad) } catch { rejected=true }
  check(rejected)
}
