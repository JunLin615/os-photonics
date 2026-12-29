'use strict'

const grating = require('../os_photonics/grating.cjs')
const base = {wavelength_nm:532, period_nm:800, thickness_nm:180,
  fill:0.5, ridge_n:1.8, groove_n:1, substrate_n:1.5}
const run = changes => grating({...base,...changes})

function near(got, want, tolerance) {
  if (!(Math.abs(got-want) <= tolerance)) {
    throw new Error('Expected ' + want + ' +/- ' + tolerance + ', got ' + got)
  }
}

// Air / n=1.5 quarter-wave film / air at normal incidence.
function quarter(slices) {
  return run({slices, thickness_nm:532/6, substrate_n:1,
    ridge_n:1.5, fill:1, harmonics:0}).orders[0]
}
const film = quarter(80)
near(film.r[0], -5/13, 5e-5)
near(film.r[1], 0, 1e-5)
near(film.t[0], 0, 3e-5)
near(film.t[1], 12/13, 2e-5)
near((quarter(40).R-25/169)/(film.R-25/169), 4, 0.02)

// The outgoing Green function of order +1 gives, to first order
// in the permittivity contrast, t = i*d*contrast*sinc(u)*exp(i*v)/(2*pi*q).
const contrast = 1e-5
const weak = run({ridge_n:Math.sqrt(1+contrast), substrate_n:1})
const d = 2*Math.PI*180/532
const q = Math.sqrt(1-(532/800)**2)
const u = d*(1-q)/2
const v = d*(1+q)/2
const amplitude = contrast*d*Math.sin(u)/(2*Math.PI*q*u)
near(weak.orders[5].t[0], -amplitude*Math.sin(v), 1e-9)
near(weak.orders[5].t[1], amplitude*Math.cos(v), 1e-9)

const clear = run({})
near(clear.R+clear.T, 1, 1e-11)
near(clear.orders[3].T, clear.orders[5].T, 1e-12)
near(clear.orders[6].R, 0, 0) // evanescent in air
if (!(clear.orders[6].T > 0)) throw new Error('Order 2 propagates in substrate')
const lossy = run({ridge_n:[1.8,0.08], angle_deg:17, fields:true})
near(lossy.balance_error, 0, 1e-11)
if (!(lossy.A > 0 && lossy.A < 1)) throw new Error('Loss integral out of range')
near(lossy.Ey[0][4][0], 1+lossy.orders[4].r[0], 1e-13)
near(lossy.Ey[80][4][1], lossy.orders[4].t[1], 1e-13)

for (const bad of [{angle_deg:90}, {slices:0}, {fill:2}, {ridge_n:[1,-0.1]}]) {
  let rejected = false
  try { run(bad) } catch (err) { rejected = err instanceof RangeError }
  if (!rejected) throw new Error('Invalid inputs accepted')
}
