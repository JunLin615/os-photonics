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

// A homogeneous interval split on an existing node must not change a field.
const profile = {fill:0.5,ridge_n:[1.8,0.08],groove_n:1}
const split = grating({wavelength_nm:532,period_nm:800,substrate_n:1.5,
  angle_deg:17,fields:true,layers:[{...profile,thickness_nm:45},{...profile,thickness_nm:135}]})
near(split.layer_slices[0],20,0)
near(split.z_nm[20],45,0)
near(split.A,lossy.A,1e-12)
const unsplitField = lossy.Ey.flat(2)
split.Ey.flat(2).forEach((x,i) => near(x,unsplitField[i],1e-12))

// Shifting the entire stack by dx multiplies r_m and t_m by
// exp(-2 pi i m dx / P) including evanescent orders. Material loss is invariant.
const offsetCase = {wavelength_nm:532,period_nm:800,angle_deg:13,fields:true,
  layers:[{...profile,thickness_nm:87,shift_nm:-35},
    {thickness_nm:114,fill:0.4,ridge_n:1.6,groove_n:[1,0.1],shift_nm:177}]}
const offset = grating(offsetCase)
const moved = grating({...offsetCase,layers:offsetCase.layers.map(l =>
  ({...l,shift_nm:l.shift_nm+100}))})
for (const [i,o] of offset.orders.entries()) {
  const phi = -2*Math.PI*o.m*100/800
  for (const key of ['r','t']) {
    const [x,y] = o[key]
    near(moved.orders[i][key][0],x*Math.cos(phi)-y*Math.sin(phi),1e-11)
    near(moved.orders[i][key][1],x*Math.sin(phi)+y*Math.cos(phi),1e-11)
  }
}
near(offset.balance_error,0,1e-11)
near(offset.layer_absorption[0]+offset.layer_absorption[1],offset.A,1e-12)
for (const [i,a] of offset.layer_absorption.entries()) {
  if (!(a>0)) throw new Error('Expected passive layer loss')
  near(moved.layer_absorption[i],a,1e-11)
}

// Independently displaced layers should break the left/right symmetry.
// Mirror reflection interchanges opposite orders at normal incidence.
const ridge = {thickness_nm:90,fill:0.5,ridge_n:1.8,groove_n:1}
const shifted = dx => grating({wavelength_nm:532,period_nm:800,
  layers:[ridge,{...ridge,shift_nm:dx}]})
const positive = shifted(200), negative = shifted(-200)
near(positive.orders[3].T,negative.orders[5].T,1e-11)
if (Math.abs(positive.orders[3].T-positive.orders[5].T)<0.1) throw new Error('Offset ignored')

// A nonuniform mesh through two absorbing layers compared to exact film recursion.
const stack = {wavelength_nm:532,period_nm:800,angle_deg:29,substrate_n:1.4,
  layers:[{thickness_nm:43.1,fill:1,ridge_n:[1.7,0.03],groove_n:1},
    {thickness_nm:112.4,fill:1,ridge_n:[1.3,0.04],groove_n:1}]}
const exact = require('../os_photonics/film.cjs')({...stack,polarization:'s',
  layers:stack.layers.map(l => ({n:l.ridge_n,thickness_nm:l.thickness_nm}))})
const planar = grating({...stack,slices:256,harmonics:0})
for (const key of ['r','t']) for (const j of [0,1]) {
  near(planar.orders[0][key][j],exact[key][j],6e-6)
}
planar.layer_absorption.forEach((a,i) => near(a,exact.fields[i].A,2e-6))
for (const invalid of [{layers:[]},{layers:[ridge,ridge],slices:1},
  {layers:[ridge],fill:0.5},{layers:[{...ridge,shift_nm:NaN}]}]) {
  let rejected = false
  try { grating({wavelength_nm:532,period_nm:800,...invalid}) } catch (e) {
    rejected = e instanceof RangeError
  }
  if (!rejected) throw new Error('Invalid layer settings accepted')
}
