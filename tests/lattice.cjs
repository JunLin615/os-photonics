'use strict'

const lattice = require('../os_photonics/lattice.cjs')
const te = require('../os_photonics/grating.cjs')
const tm = require('../os_photonics/tm.cjs')
const base = {wavelength_nm:532,period_nm:700,thickness_nm:100,
  indices:[[1.5,1,1],[1,1.5,1],[1,1,1]],harmonics:1,slices:32}
const run = overrides => lattice({...base,...overrides})

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}

// Air / n=1.5 quarter-wave / air. Check complex amplitudes and axial order.
function slab(slices) {
  return run({indices:[[1.5]],thickness_nm:532/6,slices}).orders[4]
}
const uniform = slab(32)
near(uniform.r_xy[0][0],-5/13,1e-7)
near(uniform.t_xy[0][1],12/13,1e-7)
near(slab(16).t_xy[0][0]/uniform.t_xy[0][0],4,0.01)

// Reduce to the scalar 1D kernels. Their independent axial schemes
// approximate the same continuum-z problem at fixed Fourier truncation.
for (const [kernel,component] of [[te,1],[tm,0]]) {
  const stripe = run({indices:[[1,1.5,1]],polarization:component ? [0,1] : [1,0]})
  const reference = kernel({...base,ridge_n:1.5,groove_n:1,fill:1/3,slices:160})
  near(stripe.R,reference.R,1e-5)
  near(stripe.cross_T,0,1e-20)
  const plus = stripe.orders.find(o => o.m===1 && o.n===0)
  for (let j=0; j<2; j++) near(plus.t_xy[component][j],reference.orders[2].t[j],1e-4)
}

// Centered weak square. The first Born outgoing dyadic (I-u u^T)
// gives cross-polarized transmission proportional to -ux uy.
const pi = Math.PI, delta = 1e-5, x = 532/900, q = Math.sqrt(1-2*x*x)
const d = 2*pi*100/532, u = (1-q)*d/2, v = (1+q)*d/2
const f = delta*(Math.sin(pi/3)/pi)**2*d*Math.sin(u)/(2*q*u)
const weak = run({period_nm:900,slices:64,
  indices:[[1,1,1],[1,Math.sqrt(1+delta),1],[1,1,1]]})
const cross = weak.orders[8].t_xy[1]
near(cross[0],f*x*x*Math.sin(v),3e-11)
near(cross[1],-f*x*x*Math.cos(v),3e-11)

// A mirror changes the sign of specular x-to-y conversion. Interchanging
// reciprocal linear polarizations at normal incidence preserves reflection.
const direct = run({})
const mirror = run({indices:base.indices.slice().reverse()})
const other = run({polarization:[0,1]})
if (!(direct.cross_T>1e-4)) throw new Error('Missing polarization conversion')
for (let j=0; j<2; j++) {
  near(direct.orders[4].t_xy[1][j],-mirror.orders[4].t_xy[1][j],1e-12)
  near(direct.orders[4].r_xy[1][j],other.orders[4].r_xy[0][j],1e-12)
}
const lossy = run({indices:[[[1.5,0.03],1,1],[1,1.5,1],[1,1,1]],
  polarization:[1,[0,1]],substrate_n:1.3})
near(lossy.balance_error,0,1e-11)
near(lossy.boundary_residual,0,1e-11)
if (!(lossy.A>0 && lossy.absorption.every(a => a>=0))) throw new Error('Nonphysical loss')
if (!run({harmonics:0}).warnings.includes('incomplete_order_coverage')) {
  throw new Error('Unreported order truncation')
}
for (const bad of [{angle_deg:1},{period_nm:532},{indices:[[1],[1,2]]},{polarization:[0,0]}]) {
  let rejected = false
  try { run(bad) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Invalid or singular input accepted')
}
