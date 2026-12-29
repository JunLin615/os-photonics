'use strict'

const etalon = require('../os_photonics/etalon.cjs')
const backside = require('../os_photonics/backside.cjs')
const pulse = require('../os_photonics/pulse.cjs')

function near(x,y,tol=1e-10) {
  if (!(Math.abs(x-y)<=tol)) throw new Error('Got '+x+', expected '+y)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected etalon diagnostics')
}
const stack = {substrate_n:1.5,substrate_thickness_nm:1e6,polarization:'s'}
const center_THz = 299792.458/600, fsr = 299792.458/3e6
const source = 'synthetic'
const gaussian = {source,shape:'gaussian',center_THz,fwhm_THz:0.05}
const run = (spectrum,extra={}) => etalon({stack,spectrum,samples:96,...extra})
const g = run(gaussian,{scan_nm:[1e6,1e6+100]})
const row = g.rows[0]
near(row.T,0.953450785406)
near(row.frozen.T,row.T)
near(row.frozen.fsr_THz,fsr)
near(g.sampled_visibility,0.03280847565)
const [first,second] = row.frozen.moments
near(second.gamma[0],first.gamma[0]**4)
check(Math.abs(second.gamma[0]-first.gamma[0]**2)>0.1)
const guessed = backside({...stack,wavelength_nm:600,coherence:first.gamma[0]})
check(Math.abs(guessed.T-row.T)>1e-4)
const flat = run({...gaussian,shape:'uniform',fwhm_THz:fsr}).rows[0]
near(flat.T,12/13)
near(flat.frozen.T,12/13)

// Equal lines a free spectral range apart revive the resonant fringe
// despite nonzero variance. A monochromatic thickness scan is analytic.
const lines = weights => ({source,shape:'lines',lines:weights.map((weight,i) =>
  ({frequency_THz:center_THz+(i-Math.floor(weights.length/2))*fsr,weight}))})
near(run(lines([1,1,1])).rows[0].T,1)
const fringe = run(lines([1]),{scan_nm:[1e6,1e6+100]})
near(fringe.rows[1].T,(0.96/1.04)**2)
near(fringe.sampled_visibility,0.08/(1+0.04**2))

// Integrating pulse output over one full DFT period must give the same
// fractional energy as spectral averaging, including complex coating phases.
for (const polarization of ['s','p']) {
  const weights = [1,3,2,5,1]
  const spectrum = lines(weights)
  const plate = {...stack,polarization,angle_deg:-33,incident_n:1.1,
    layers:[{n:[1.7,0.04],thickness_nm:90}],back_layers:[{n:1.3,thickness_nm:75}]}
  const avg = run(spectrum,{stack:plate}).rows[0]
  const p = pulse({omega0_rad_fs:2*Math.PI*center_THz/1000,domega_rad_fs:2*Math.PI*fsr/1000,
    amplitudes:weights.map((w,j) => [Math.sqrt(w)*Math.cos(j),Math.sqrt(w)*Math.sin(j)]),
    stack:{incident_n:plate.incident_n,substrate_n:1,angle_deg:plate.angle_deg,polarization,
      layers:[...plate.layers,{n:1.5,thickness_nm:1e6},...plate.back_layers]}})
  near(avg.T,p.transmitted.energy_J_m/p.incident.energy_J_m)
  near(avg.R,p.reflected.energy_J_m/p.incident.energy_J_m)
  near(avg.front_A,p.layer_J_m[0]/p.incident.energy_J_m)
  near(avg.balance_error,0)
  check(Math.abs(avg.frozen.moments[0].gamma[1])>1e-3)
}
const coarse = run(gaussian,{samples:8}).rows[0]
check(coarse.warnings.includes('frequency_grid'))
const tail = run(gaussian,{terms:1}).rows[0]
check(tail.warnings.includes('return_tail') && Math.abs(tail.difference_T)<tail.frozen.tail_bound)
const dispersive = run({source,shape:'lines',lines:[
  {frequency_THz:498,weight:1},{frequency_THz:503,weight:2}]},
  {stack:{...stack,incident_n:1.1,angle_deg:26,
    substrate_n:{source,samples:[[580,1.8,0],[620,1.3,0]]}}}).rows[0]
check(dispersive.warnings.includes('frozen_disagreement'))
for (const bad of [{stack:{...stack,coherence:0.4}}, {samples:7},
  {spectrum:{...gaussian,source:''}}, {spectrum:lines([1,-1])}]) {
  let rejected = false
  try { run(gaussian,bad) } catch (e) { rejected = true }
  check(rejected)
}
