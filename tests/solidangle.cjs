'use strict'

const collect = require('../os_photonics/solidangle.cjs')
function check(ok) {
  if (!ok) throw new Error('Unexpected collection status')
}
function near(value,target,tol=1e-12) {
  if (!(Math.abs(value-target)<=tol)) throw new Error('Got '+value+', expected '+target)
}
const single = {wavelength_nm:532,pitch_nm:20,cells:[{ijk:[0,0,0],n:1.5}],
  axis:[0,0,1],na:1}
const forward = collect(single)
check(forward.status==='within_limits')
near(forward.fraction,0.5)
near(forward.p_nm2/forward.s_nm2,1/3)
near(forward.solid_angle_sr,2*Math.PI)
near(collect({...single,na:0}).collected_nm2,0)
near(collect({...single,na:1e-9}).solid_angle_sr,Math.PI*1e-18,1e-32)
check(collect({...single,cells:[{ijk:[0,0,0],n:1}]}).fraction===null)

// Integrate 1-u_x² analytically for both parallel and transverse cone axes.
const host = {...single,background_n:1.25,na:1}
const c = 0.6
const transverse = collect(host)
const axial = collect({...host,axis:[1,0,0]})
near(transverse.fraction,(4-3*c-c**3)/8)
near(axial.fraction,(2-3*c+c**3)/4)
near(axial.s_nm2,0)
near(collect({...host,axis:[0.6,0,0.8]}).fraction,
  0.36*axial.fraction+0.64*transverse.fraction)

for (const sign of [-1,1]) {
  const circular = collect({...single,polarization:[1,[0,sign],0]})
  near(circular.V_nm2/circular.source.scattering_nm2,sign*3/8)
  near(circular.U_nm2,0)
}

const pair = {...single,cells:[...single.cells,{ijk:[6,7,4],n:[1.4,0.01]}],
  axis:[0.6,0,0.8],na:0.8}
const cone = collect(pair)
const other = collect({...pair,solver:'iterative'})
check(cone.status==='within_limits' && other.status==='within_limits')
for (const key of ['collected_nm2','p_nm2','s_nm2','Q_nm2','U_nm2','V_nm2']) {
  near(cone[key],other[key],1e-10)
}
near(collect({...pair,na:1}).fraction+collect({...pair,na:1,axis:[-0.6,0,-0.8]}).fraction,1)
near(collect({...pair,origin_nm:[30,-100,200]}).fraction,cone.fraction)
const sparse = collect({...pair,cone_polar:2,cone_azimuth:3})
check(sparse.status==='unresolved' && sparse.reasons.includes('polar_collected_nm2')
  && sparse.reasons.includes('azimuth_collected_nm2'))
const failed = collect({...pair,solver:'iterative',max_iterations:0})
check(failed.status==='source_unresolved' && !('fraction' in failed))
for (const bad of [{axis:[0,0,0]},{na:1.01},{na:-1},{cone_azimuth:2}]) {
  let rejected = false
  try { collect({...single,...bad}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}
