'use strict'
const fit=require('../os_photonics/oscfit.cjs')
const example=require('../os_photonics/examples.cjs').oscfit
const film=require('../os_photonics/film.cjs')
function check(test) { if (!test) throw Error('oscillator regression') }
const a=fit(example)
check(a.status==='accepted' && Math.abs(a.strengths[0]-0.72)<1e-6 &&
  Math.abs(a.strengths[1]-0.04)<1e-6)
const observations=example.observations.map(row=>({...row}))
observations[1].k+=0.01
const b=fit({...example,observations})
check(b.status==='holdout_mismatch' && !b.material &&
  b.strengths.every((f,i)=>f===a.strengths[i]))
const same=example.lines[0]
check(fit({...example,lines:[same,same]}).status==='unresolved_basis')
const device={substrate_n:1.5,layers:[{n:a.material,thickness_nm:100}],polarization:'p',angle_deg:35}
const out=film({...device,wavelength_nm:532})
check(out.A>0 && Math.abs(out.balance_error)<1e-12)
let refused=false
try { film({...device,wavelength_nm:720}) } catch(e) { refused=e instanceof RangeError }
check(refused)
// With n below the fixed background and a line entirely above the
// frequency band, any positive strength worsens both residuals.
const low=fit({...example,lines:[same],observations:observations.map(r=>({...r,n:1.2,k:0}))})
check(low.strengths[0]===0 && low.status==='fit_mismatch')
