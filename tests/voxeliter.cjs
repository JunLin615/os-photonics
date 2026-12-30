'use strict'

const iterate = require('../os_photonics/voxeliter.cjs')
const direct = require('../os_photonics/voxel.cjs')
const mie = require('../os_photonics/mie.cjs')

function near(actual,expected,tol) {
  if (!(Math.abs(actual-expected)<=tol)) throw new Error('Got '+actual+', expected '+expected)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected iterative solver status')
}

const small = {
  wavelength_nm:532,pitch_nm:20,background_n:1.1,polarization:[1,[0,1],0],
  cells:[{ijk:[0,0,0],n:1.5},{ijk:[1,0,0],n:[1.4,0.01]},{ijk:[0,1,1],n:[1.2,0.03]}],
  fields:true,restart:2,rtol:1e-12
}
const dense = direct(small)
const solution = iterate(small)
check(solution.status==='converged' && solution.iterations>small.restart)
check(solution.residual<=small.rtol)
near(solution.history.at(-1).residual,solution.residual,0)
for (const channel of ['extinction_nm2','scattering_nm2','absorption_nm2']) {
  near(solution[channel],dense[channel],1e-10)
}
for (const [i,m] of dense.moments.entries()) {
  const approx = solution.moments[i]
  m.exciting.flat().forEach((v,j) => near(approx.exciting.flat()[j],v,1e-12))
  m.moment_nm3.flat().forEach((v,j) => near(approx.moment_nm3.flat()[j],v,1e-9))
}
dense.far_field[37].F_nm.flat().forEach((v,j) =>
  near(solution.far_field[37].F_nm.flat()[j],v,1e-12))

const short = iterate({...small,max_iterations:1})
check(short.status==='iteration_limit' && short.residual>small.rtol)
check(!('scattering_nm2' in short))
const undersampled = iterate({...small,polar_nodes:2,azimuth_nodes:3})
check(undersampled.status==='power_unresolved' && undersampled.residual<=small.rtol)
const transparent = iterate({...small,cells:[{ijk:[0,0,0],n:1.1}]})
near(transparent.iterations,0,0)
near(transparent.scattering_nm2,0,1e-26)

// The first center-inclusion sphere skipped by the direct 64-cell budget.
// Rescale to the exact volume of a radius 50 nm sphere in vacuum.
const cells = [], n = [1.5,0.01], radius_nm = 50, wavelength_nm = 532
for (let i=-2; i<=2; i++) for (let j=-2; j<=2; j++) for (let k=-2; k<=2; k++) {
  if (i*i+j*j+k*k<=2.5**2) cells.push({ijk:[i,j,k],n})
}
near(cells.length,81,0)
const pitch_nm = radius_nm*Math.cbrt(4*Math.PI/(3*cells.length))
const sphere = {wavelength_nm,pitch_nm,cells}
const skipped = iterate({...sphere,max_cells:64})
check(skipped.status==='over_budget' && skipped.matvecs===0 && skipped.residual===null)
const grid = iterate(sphere)
const exact = mie({wavelength_nm,radius_nm,n})
check(grid.status==='converged' && grid.residual<=1e-10)
near(grid.diagnostics.volume_nm3,4*Math.PI*radius_nm**3/3,1e-8)
near(grid.balance_error_nm2/exact.extinction_nm2,0,1e-9)
for (const key of ['extinction_nm2','scattering_nm2','absorption_nm2']) {
  near(grid[key]/exact[key],1,0.01)
}

{
  const q={wavelength_nm:532,force_irradiance_W_m2:1000,counter:{amplitude:[0,1]},
    sphere:{radius_nm:150,diameter_cells:3,n:[1.5,.01]}}
  const a=iterate(q)
  const b=iterate({...q,counter:{amplitude:[0,-1]}})
  const c=iterate({...q,counter:{amplitude:[-1,0]},sphere:{...q.sphere,center_nm:[0,0,532/8]}})
  const m=a.momentum
  check(m.longitudinal_N<0&&m.recoil_grid_change_N<1e-31)
  near(m.longitudinal_N,-b.momentum.longitudinal_N,1e-29)
  near(m.longitudinal_N,c.momentum.longitudinal_N,1e-29)
  near(a.absorption_nm2,b.absorption_nm2,1e-7)
  near(m.extinction_by_wave_nm2.reduce((x,y)=>x+y),a.extinction_nm2,1e-8)
  const one=iterate({wavelength_nm:532,pitch_nm:20,cells:[{ijk:[0,0,0],n:[1.5,.01]}],
    force_irradiance_W_m2:1000})
  near(one.momentum.longitudinal_N,one.extinction_nm2*1e-15/299792458,1e-34)
  check(!iterate({...q,max_iterations:0}).momentum)
}
