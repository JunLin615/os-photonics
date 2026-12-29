'use strict'

const dipoles = require('../os_photonics/dipoles.cjs')
const sphere = {center_nm:[0,0,0],radius_nm:10,n:1.5}
const run = changes => dipoles({wavelength_nm:532,spheres:[sphere],...changes})

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}

// Single sphere, corrected Rayleigh cross section in a dielectric host.
for (const background_n of [1,1.3,1.5]) {
  const k = 2*Math.PI*background_n/532
  const m = 1.5/background_n
  const alpha = 1000*(m*m-1)/(m*m+2)
  const rayleigh = 8*Math.PI*k**4*alpha**2/3/(1+(2*k**3*alpha/3)**2)
  const r = run({background_n,fields:true})
  near(r.scattering_nm2,rayleigh,1e-14)
  near(r.extinction_nm2,rayleigh,1e-14)
  near(r.absorption_nm2,0,0)
  near(r.far_field.reduce((s,f) => s+f.weight_sr,0),4*Math.PI,2e-13)
  for (const {direction,F_nm} of r.far_field) {
    for (let i=0; i<2; i++) {
      near(F_nm.reduce((s,v,j) => s+direction[j]*v[i],0),0,1e-15)
    }
  }
}

// Electrostatic dimer aligned parallel vs perpendicular to polarization.
// In the uniform, symmetric mode the coupling eigenvalues are 2/r³ and -1/r³.
const spheres = [sphere,{...sphere,center_nm:[100,0,0]}]
const bare = 1000*1.25/4.25
for (const i of [0,1]) {
  const polarization = i===0 ? [1,0,0] : [0,1,0]
  const pair = run({wavelength_nm:1e8,spheres,polarization})
  const expected = bare/(1-(i===0 ? 2 : -1)*bare/100**3)
  near(pair.moments[0].moment_nm3[i][0],expected,1e-10)
}

const cluster = {
  spheres:[sphere,{center_nm:[115,25,44],radius_nm:11,n:[1.4,0.003]},
    {center_nm:[20,280,75],radius_nm:9,n:1.6},{center_nm:[10,14,480],radius_nm:10,n:1.5}],
  polarization:[1,[0,1],0]
}
const fine = run(cluster)
const coarse = run({...cluster,polar_nodes:2,azimuth_nodes:4})
near(fine.balance_error_nm2,0,1e-11)
if (!(fine.absorption_nm2>0 && Math.abs(coarse.balance_error_nm2)>0.01)) {
  throw new Error('Expected material absorption and coarse angular error')
}
near(fine.absorption_nm2,fine.moments[1].absorption_nm2,0)
near(fine.extinction_nm2,coarse.extinction_nm2,0)
const shifted = run({...cluster,spheres:cluster.spheres.map(s =>
  ({...s,center_nm:s.center_nm.map(v => v+50)}))})
near(fine.scattering_nm2,shifted.scattering_nm2,1e-13)
near(fine.absorption_nm2,shifted.absorption_nm2,1e-13)

for (const bad of [{direction:[1,0,0]}, {polarization:[0,0,0]},
  {spheres:[sphere,sphere]}, {spheres:[{...sphere,n:[1,-0.2]}]}]) {
  let rejected = false
  try { run(bad) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Expected rejection')
}
