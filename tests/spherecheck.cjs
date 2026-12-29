'use strict'

const spherecheck = require('../os_photonics/spherecheck.cjs')
const input = {wavelength_nm:532,radius_nm:50,n:[1.5,0.01],
  diameters:[2,3,4,5],max_cells:64,rtol:0.05,atol_nm2:1e-8,volume_rtol:0.1}
const channels = ['extinction_nm2','scattering_nm2','absorption_nm2']

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected sphere comparison status')
}

const cut = spherecheck(input)
const matched = spherecheck({...input,match_volume:true})
near(cut.reference.scattering_nm2,222.2535275,1e-6)
near(cut.reference.absorption_nm2,109.4497279,1e-6)
near(cut.reference.volume_nm3,4*Math.PI*50**3/3,1e-8)
for (const [i,count] of [8,19,32,81].entries()) {
  const a = cut.grids[i], b = matched.grids[i]
  near(a.cells,count,0)
  near(a.unknowns,3*count,0)
  near(a.dense_matrix_bytes,16*(3*count)**2,0)
  near(a.volume_nm3,count*(100/(i+2))**3,1e-8)
  near(b.volume_relative,0,1e-14)
  near(b.nominal_volume_relative,a.volume_relative,1e-14)
  if (count>64) {
    check(a.status==='over_budget' && b.status==='over_budget')
    check(!('scattering_nm2' in a) && !('errors' in b))
    continue
  }
  check(a.status==='outside_limits' && b.status==='within_limits')
  near(b.balance_error_nm2,0,1e-9)
  for (const key of channels) {
    near(a.errors[key].delta,a[key]-cut.reference[key],1e-12)
    near(b.errors[key].relative,b[key]/matched.reference[key]-1,1e-12)
    if (i>0) near(b.refinement.changes_nm2[key],Math.abs(b[key]-matched.grids[i-1][key]),1e-12)
  }
}
near(cut.grids[2].errors.scattering_nm2.relative,-0.08458976,1e-7)
near(matched.grids[2].errors.scattering_nm2.relative,0.00327416,1e-7)

// In the small-particle limit a single equal-volume site gives the
// Rayleigh sphere response. Zero reference loss has no relative error.
const tiny = spherecheck({wavelength_nm:532,radius_nm:1,n:1.5,
  diameters:[1],match_volume:true})
const rayleigh = 8*Math.PI/3*(2*Math.PI/532)**4*(1.25/4.25)**2
near(tiny.grids[0].scattering_nm2/rayleigh,1,1e-10)
near(tiny.reference.scattering_nm2/rayleigh,1,1e-5)
check(tiny.grids[0].errors.absorption_nm2.relative===null)
check(tiny.grids[0].status==='computed')

const limited = spherecheck({...input,diameters:[2,3],max_cells:8,n:3})
check(limited.grids[0].status==='unresolved' && limited.grids[1].status==='over_budget')
for (const bad of [{diameters:[3,2]}, {max_cells:65}, {atol_nm2:undefined}]) {
  let rejected = false
  try { spherecheck({...input,...bad}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}

// Isolate iteration sensitivity at fixed geometry before comparing grids.
const larger = {...input,solver:'iterative',diameters:[4,5,6],max_cells:81,match_volume:true}
const expanded = spherecheck(larger)
check(cut.solver==='direct' && expanded.solver==='iterative')
const [overlap,fine,skipped] = expanded.grids
check(skipped.status==='over_budget' && skipped.cells===136)
check(fine.status==='within_limits' && fine.iteration.status==='converged')
check(fine.iteration.residual<=1e-10 && fine.iteration.budget.max_cells===81)
check(fine.refinement.from_diameter_cells===4)
near(fine.errors.scattering_nm2.relative,0.00815426,1e-8)
near(fine.refinement.changes_nm2.scattering_nm2,1.08462064,1e-7)
const tight = spherecheck({...larger,diameters:[5],iteration_rtol:1e-12}).grids[0]
check(tight.iteration.residual<=1e-12)
for (const key of channels) {
  near(overlap[key],matched.grids[2][key],1e-6)
  near(fine[key],tight[key],1e-6)
  near(expanded.reference.order_changes[key],0,1e-9)
}
const short = spherecheck({...larger,max_iterations:11})
check(short.grids[0].status==='within_limits')
check(short.grids[1].status==='unresolved' && short.grids[1].reasons[0]==='iteration_limit')
check(!('errors' in short.grids[1]))
const sparse = spherecheck({...larger,diameters:[5],polar_nodes:2,azimuth_nodes:3}).grids[0]
check(sparse.status==='unresolved' && sparse.iteration.status==='power_unresolved')
check(Math.abs(sparse.balance_error_nm2)>1e-4 && !('refinement' in sparse))
for (const bad of [{solver:'automatic'}, {restart:1}, {solver:'iterative',iteration_rtol:0},
  {solver:'iterative',max_cells:1025}]) {
  let rejected = false
  try { spherecheck({...input,...bad}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}
