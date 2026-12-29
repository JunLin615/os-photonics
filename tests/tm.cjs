'use strict'

const tm = require('../os_photonics/tm.cjs')
const base = {wavelength_nm:532, period_nm:800, thickness_nm:180,
  fill:0.5, ridge_n:1.8, groove_n:1, substrate_n:1.5}
const run = changes => tm({...base,...changes})

function near(got, want, tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}

// An oblique quarter-wave film transforms load impedance Z2 to Z1²/Z2.
// The TM tangential electric to magnetic field ratio is Z = q/n².
function slab(slices) {
  return run({angle_deg:30,ridge_n:1.5,fill:1,substrate_n:1.3,
    thickness_nm:532/(4*Math.sqrt(2)),harmonics:0,slices}).orders[0]
}
const Z0 = Math.sqrt(0.75), Z1 = Math.sqrt(2)/2.25, Z2 = 1.2/1.69
const r = (Z1**2-Z0*Z2)/(Z1**2+Z0*Z2)
const t = 2*Z1*Z2/(Z1**2+Z0*Z2)
const film = slab(80)
near(film.r[0],r,5e-5)
near(film.r[1],0,4e-6)
near(film.t[0],0,3e-5)
near(film.t[1],t,1e-5)
near(film.T,t*t*Z0/Z2,3e-5)
near((slab(40).r[0]-r)/(film.r[0]-r),4,0.01)
const brewster = run({angle_deg:Math.atan(1.5)*180/Math.PI,
  ridge_n:1.5,fill:1,harmonics:0})
near(brewster.R,0,5e-9)

// First Born +1 order in air. The TM polarization factor is the dot
// product of incoming and outgoing unit wave vectors.
const delta = 1e-5, s = 0.2, c = Math.sqrt(1-s*s)
const x = s+532/800, q = Math.sqrt(1-x*x)
const d = 2*Math.PI*180/532, u = d*(c-q)/2, v = d*(c+q)/2
const a = delta*(s*x+c*q)*d*Math.sin(u)/(2*Math.PI*q*u)
const weak = run({substrate_n:1,ridge_n:Math.sqrt(1+delta),
  angle_deg:Math.asin(s)*180/Math.PI}).orders[5]
near(weak.t_H[0],-a*Math.sin(v),5e-10)
near(weak.t_H[1],a*Math.cos(v),5e-10)
near(weak.t[0],-a*Math.sin(v)*q/c,5e-10)

const clear = run({})
near(clear.R+clear.T,1,1e-11)
near(clear.orders[3].T,clear.orders[5].T,1e-12)
near(clear.orders[6].R,0,0)
const lossy = run({ridge_n:[1.8,0.08],angle_deg:17,fields:true})
near(lossy.balance_error,0,1e-10)
if (!(lossy.A>0 && lossy.A<1 && lossy.absorption.every(x => x>=0))) {
  throw new Error('Nonphysical loss')
}
near(lossy.Hy[0][4][0],1+lossy.orders[4].r_H[0],1e-13)
near(lossy.Hy[80][4][1],lossy.orders[4].t_H[1],1e-13)
near(lossy.absorption.length,80,0)

near(clear.R,0.04882850746798879,1e-12)

// A flat profile shifted by P/4 should rotate the +1 amplitude by -i.
const quarterShift = run({shift_nm:200})
near(quarterShift.orders[5].t[0],clear.orders[5].t[1],1e-11)
near(quarterShift.orders[5].t[1],-clear.orders[5].t[0],1e-11)

// Independent first Born integral over two intervals of unequal thickness.
// Include the longitudinal mismatch and each ridge's absolute lateral phase.
const weakLayer = {fill:0.5,ridge_n:Math.sqrt(1+delta),groove_n:1}
const weakStack = [{...weakLayer,thickness_nm:59,shift_nm:0},
  {...weakLayer,thickness_nm:121,shift_nm:200}]
let start = 0
const expected = [0,0]
for (const layer of weakStack) {
  const h = d*layer.thickness_nm/180
  const half = h*(c-q)/2
  const phase = q*d+(c-q)*(start+h/2)-2*Math.PI*layer.shift_nm/800
  const f = delta*(s*x+c*q)*h*Math.sin(half)/(2*Math.PI*q*half)
  expected[0] -= f*Math.sin(phase)
  expected[1] += f*Math.cos(phase)
  start += h
}
const diffracted = tm({wavelength_nm:532,period_nm:800,angle_deg:Math.asin(s)*180/Math.PI,
  harmonics:2,slices:128,layers:weakStack}).orders[3].t_H
near(diffracted[0],expected[0],2e-10)
near(diffracted[1],expected[1],2e-10)


