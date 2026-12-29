'use strict'

const nearfield = require('../os_photonics/nearfield.cjs')
const voxel = require('../os_photonics/voxel.cjs')
const device = {wavelength_nm:532,pitch_nm:20,cells:[{ijk:[0,0,0],n:1.5}]}
const k = 2*Math.PI/device.wavelength_nm

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}

// On the dipole axis magnetic and far fields vanish. The longitudinal
// electric field magnitude is 2 |p| sqrt(1 + (kr)^2)/r^3.
const {samples:[axis,close,far]} = nearfield({device,
  points_nm:[[100,0,0],[0,0,100],[0,0,10000]]})
const p = voxel(device).moments[0].moment_nm3[0]
near(Math.hypot(...axis.scattered.E[0]),2*Math.hypot(...p)*Math.hypot(1,k*100)/100**3,1e-16)
near(Math.hypot(...axis.scattered.H.flat()),0,0)
near(Math.hypot(...axis.far.F_nm.flat()),0,0)
if (axis.far.H_error.relative!==null) throw new Error('Undefined relative error expected')
near(close.scattered.flux[2]/far.scattered.flux[2],1e4,1e-8)
near(close.incident.flux[2],1,1e-14)
if (!(close.far.E_error.relative>1 && far.far.E_error.relative<0.009)) {
  throw new Error('Expected radiative limit')
}

// Independent centered differences of Maxwell curls in the source-free host.
// With H scaled by the host impedance, curl E = i k H and curl H = -i k E.
const cluster = {...device,polarization:[1,[0,1],0],background_n:1.2,
  cells:[...device.cells,{ijk:[1,1,0],n:[1.4,0.01]}]}
const x = [60,40,70], h = 0.001
const points_nm = [x]
for (let i=0; i<3; i++) {
  for (const sign of [1,-1]) points_nm.push(x.map((v,j) => v+(i===j ? h*sign : 0)))
}
const values = nearfield({device:cluster,points_nm}).samples.map(s => s.scattered)
function derivative(field,component,axis,part) {
  return (values[1+2*axis][field][component][part]-values[2+2*axis][field][component][part])/(2*h)
}
for (const [field,other,sign] of [['E','H',1],['H','E',-1]]) {
  for (let i=0; i<3; i++) {
    const j = (i+1)%3, l = (i+2)%3
    for (let part=0; part<2; part++) {
      const curl = derivative(field,l,j,part)-derivative(field,j,l,part)
      near(curl,sign*k*1.2*(part===0 ? -1 : 1)*values[0][other][i][1-part],2e-13)
    }
  }
}

// Reuse one previously calculated angular direction to compare complex phases.
const ray = voxel({...cluster,fields:true}).far_field[45]
const [sample] = nearfield({device:cluster,points_nm:[ray.direction.map(v => v*1e5)]}).samples
ray.F_nm.flat().forEach((v,j) => near(sample.far.F_nm.flat()[j],v,1e-14))
for (const point of [[0,0,0],[10,10,0],[0,0,-10]]) {
  let rejected = false
  try { nearfield({device,points_nm:[point]}) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Probe inside a cell or on its surface')
}
