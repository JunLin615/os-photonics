'use strict'

const voxel = require('../os_photonics/voxel.cjs')
const mie = require('../os_photonics/mie.cjs')

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}

// Two touching cubic cells aligned with E. The symmetric solution is
// p = alpha0 / (1 - i(2/3)k³ alpha0 - Gxx alpha0) for each site.
// Form it directly from original cell volume and host-relative eps.
const pi = Math.PI
const d = 20, wavelength_nm = 532, host = 1.2, k = 2*pi*host/wavelength_nm
const cells = [0,1].map(i => ({ijk:[i,0,0],n:[1.5,0.04]}))
const input = {wavelength_nm,background_n:host,cells,pitch_nm:d}
const pair = voxel(input)
const real = (1.5**2-0.04**2)/host**2, imag = 2*1.5*0.04/host**2
const volume = 3*d**3/(4*pi)
const den = (real+2)**2+imag**2
const ar = volume*((real-1)*(real+2)+imag**2)/den
const ai = volume*3*imag/den
const t = k*d
const gr = 2*(Math.cos(t)+t*Math.sin(t))/d**3
const gi = 2*(Math.sin(t)-t*Math.cos(t))/d**3+2*k**3/3
const u = 1-gr*ar+gi*ai, v = -gr*ai-gi*ar
const [px,py] = pair.moments[0].moment_nm3[0]
near(px,(ar*u+ai*v)/(u*u+v*v),1e-10)
near(py,(ai*u-ar*v)/(u*u+v*v),1e-10)
near(pair.absorption_nm2,8*pi*k*ai/(u*u+v*v),1e-12)
near(pair.balance_error_nm2,0,1e-12)

// Preserve volume while refining a spherical proxy. The cubic boundary
// changes with each shell, so errors need not decrease monotonically.
const radius_nm = 50, n = [1.5,0.01]
const reference = mie({wavelength_nm,radius_nm,n})
function shell(limit) {
  const grid = []
  for (let i=-2;i<=2;i++) {
    for (let j=-2;j<=2;j++) {
      for (let l=-2;l<=2;l++) {
        if (i*i+j*j+l*l<=limit) grid.push({ijk:[i,j,l],n})
      }
    }
  }
  const pitch_nm = radius_nm*Math.cbrt(4*pi/(3*grid.length))
  const r = voxel({wavelength_nm,pitch_nm,cells:grid})
  near(r.diagnostics.volume_nm3,4*pi*radius_nm**3/3,1e-8)
  near(r.balance_error_nm2,0,1e-9)
  return r
}
const coarse = shell(0)
const fine = shell(2)
near(coarse.absorption_nm2/reference.absorption_nm2,0.842047,1e-6)
near(fine.scattering_nm2/reference.scattering_nm2,1,0.009)
near(fine.absorption_nm2/reference.absorption_nm2,1,0.006)

for (const bad of [{cells:[cells[0],cells[0]]},{pitch_nm:0},
  {cells:[{ijk:[0.2,0,0],n:1}]},{cells:cells.map(c => ({...c,n:3}))}]) {
  let rejected = false
  try { voxel({...input,...bad}) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Expected invalid or unsupported grid rejection')
}
