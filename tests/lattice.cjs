'use strict'

const lattice = require('../os_photonics/lattice.cjs')
const film = require('../os_photonics/film.cjs')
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
for (const bad of [{angle_deg:90},{period_nm:532},{indices:[[1],[1,2]]},{polarization:[0,0]}]) {
  let rejected = false
  try { run(bad) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Invalid or singular input accepted')
}

// Compare complex oblique slab data at a rotated azimuth to the exact
// film recursion. This exercises the tangential p impedance and s flux.
const phi = 31*pi/180, theta = 22*pi/180
const cp = Math.cos(phi), sp = Math.sin(phi)
for (const [pol,basis] of [['p',[cp,sp]],['s',[-sp,cp]]]) {
  const medium = [1.6,0.02]
  const test = run({angle_deg:22,azimuth_deg:31,substrate_n:1.3,
    indices:[[medium]],polarization:basis,slices:96})
  const analytic = film({wavelength_nm:532,angle_deg:22,polarization:pol,
    substrate_n:1.3,layers:[{n:medium,thickness_nm:100}]})
  near(test.R,analytic.R,1e-5)
  near(test.T,analytic.T,1e-5)
  near(test.cross_T,0,1e-20)
  for (let j=0; j<2; j++) for (let part=0; part<2; part++) {
    near(test.orders[4].t_xy[j][part],basis[j]*analytic.t[part],7e-5)
  }
}

// A 2D oblique Born reference including both Cartesian components.
// The outgoing projector acts on s=(-sin(phi),cos(phi),0).
const oblique = run({angle_deg:22,azimuth_deg:31,polarization:[-sp,cp],slices:80,
  indices:[[1,1,1],[1,Math.sqrt(1+delta),1],[1,1,1]]})
const K = [Math.sin(theta)*cp-532/700,Math.sin(theta)*sp-532/700]
const qz = Math.sqrt(1-K[0]**2-K[1]**2)
const mismatch = (Math.cos(theta)-qz)*d/2
const center = (Math.cos(theta)+qz)*d/2
const factor = delta*(Math.sin(pi/3)/pi)**2*d*Math.sin(mismatch)/(2*qz*mismatch)
const dot = -sp*K[0]+cp*K[1]
for (let j=0; j<2; j++) {
  const projected = ([-sp,cp][j]-dot*K[j])*factor
  const transmitted = oblique.orders[0].t_xy[j]
  near(transmitted[0],-projected*Math.sin(center),3e-11)
  near(transmitted[1],projected*Math.cos(center),3e-11)
}

// Rotate the grid, azimuth and electric vector together by a quarter turn.
// This maps every signed order (m,n) to (-n,m).
const patterned = {angle_deg:22,azimuth_deg:31,polarization:[1,[0,1]],substrate_n:1.3,
  indices:[[[1.5,0.03],1,1],[1,1.5,1],[1,1,1]]}
const before = run(patterned)
const rotated = patterned.indices[0].map((_,j) => patterned.indices.map(row => row[j]).reverse())
const after = run({...patterned,indices:rotated,azimuth_deg:121,polarization:[[0,-1],1]})
near(before.balance_error,0,1e-11)
near(after.cross_T,before.cross_T,1e-12)
near(after.cross_R,before.cross_R,1e-12)
for (const o of before.orders) {
  const counterpart = after.orders.find(a => a.m===-o.n && a.n===o.m)
  near(o.T,counterpart.T,1e-12)
  for (let j=0; j<2; j++) {
    near(o.t_xy[0][j],counterpart.t_xy[1][j],1e-12)
    near(o.t_xy[1][j],-counterpart.t_xy[0][j],1e-12)
  }
}

const report = run({slices:16,refinement:{harmonics:2,slices:32}}).refinement
near(report.fourier.changes.cross_T,0.00016339090074,1e-12)
near(report.axial.changes.cross_T,0.00000101759367,1e-12)
if (!report.all_propagating_orders || report.fourier.orders.length!==10) {
  throw new Error('Incorrect matched propagating orders')
}
if (!run({angle_deg:40}).warnings.includes('incomplete_order_coverage')) {
  throw new Error('Shifted diffraction cone omitted an order')
}

// Unequal periods and a non-square, absorbing pixel map. A +90° rotation
// maps (Px,Py) to (Py,Px) and (m,n) to (-n,m) including evanescent orders.
const rect = {...patterned,period_nm:630,period_y_nm:760,
  indices:[[[1.5,0.03],1,1],[1,1.5,1]]}
const first = run(rect)
const turn = rect.indices[0].map((_,j) => rect.indices.map(row => row[j]).reverse())
const second = run({...rect,period_nm:760,period_y_nm:630,
  indices:turn,azimuth_deg:121,polarization:[[0,-1],1]})
near(first.balance_error,0,1e-11)
near(first.nearest_omitted_kxy_norm,second.nearest_omitted_kxy_norm,1e-12)
near(first.A,second.A,1e-12)
for (const a of first.orders) {
  const b = second.orders.find(o => o.m===-a.n && o.n===a.m)
  near(a.R,b.R,1e-12)
  near(a.T,b.T,1e-12)
  near(a.kxy_over_k0[0],b.kxy_over_k0[1],1e-12)
  near(a.kxy_over_k0[1],-b.kxy_over_k0[0],1e-12)
  for (const field of ['r_xy','t_xy']) for (let j=0; j<2; j++) {
    near(a[field][0][j],b[field][1][j],1e-12)
    near(a[field][1][j],-b[field][0][j],1e-12)
  }
}

// A stripe varying only in y must use Py even when Px is subwavelength.
for (const [kernel,component] of [[te,0],[tm,1]]) {
  const stripe = run({period_nm:370,period_y_nm:700,indices:[[1],[1.5],[1]],
    polarization:component ? [0,1] : [1,0]})
  const ref = kernel({...base,ridge_n:1.5,groove_n:1,fill:1/3,slices:160})
  near(stripe.R,ref.R,1e-5)
  const plus = stripe.orders.find(o => o.m===0 && o.n===1)
  near(plus.kxy_over_k0[1],532/700,1e-14)
  for (let j=0; j<2; j++) near(plus.t_xy[component][j],ref.orders[2].t[j],1e-4)
}
const omittedY = run({period_y_nm:1100,slices:4,refinement:{harmonics:2,slices:8}})
near(omittedY.nearest_omitted_kxy_norm,2*532/1100,1e-14)
if (!omittedY.warnings.includes('incomplete_order_coverage') ||
    omittedY.refinement.all_propagating_orders ||
    omittedY.refinement.grids[3].warnings.includes('incomplete_order_coverage')) {
  throw new Error('Incorrect y order coverage')
}
near(run({period_y_nm:700}).R,direct.R,0)
for (const period_y_nm of [0,-2,null,Infinity]) {
  let rejected = false
  try { run({period_y_nm}) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Invalid second period accepted')
}

// Splitting a lossy two-dimensional profile at an existing slice face
// should leave complex fields and local dissipated power unchanged.
const geometry = {wavelength_nm:532,period_nm:630,period_y_nm:760,slices:20}
const profile = {indices:rect.indices,shift_x_nm:40,shift_y_nm:-80}
const whole = lattice({...geometry,...profile,thickness_nm:100})
const parts = lattice({...geometry,layers:[{...profile,thickness_nm:30},
  {...profile,thickness_nm:70}]})
near(parts.layer_slices[0],6,0)
near(parts.z_nm[6],30,0)
near(parts.layer_absorption[0],whole.absorption.slice(0,6).reduce((a,b) => a+b,0),1e-13)
near(parts.A,whole.A,1e-13)
for (const [i,o] of parts.orders.entries()) for (const key of ['r_xy','t_xy']) {
  o[key].flat().forEach((v,j) => near(v,whole.orders[i][key].flat()[j],1e-12))
}

// Independent oblique p-polarized lossy film, unequal thicknesses.
const films = [{n:[1.3,0.04],thickness_nm:40},{n:[1.8,0.02],thickness_nm:60}]
const analytic = film({wavelength_nm:532,angle_deg:25,substrate_n:1.4,
  polarization:'p',layers:films})
const pair = lattice({...geometry,slices:128,harmonics:0,angle_deg:25,substrate_n:1.4,
  layers:films.map(({n,thickness_nm}) => ({indices:[[n]],thickness_nm}))})
near(pair.R,analytic.R,1e-5)
near(pair.T,analytic.T,1e-5)
near(pair.balance_error,0,1e-12)
pair.layer_absorption.forEach((v,i) => near(v,analytic.fields[i].A,5e-6))

// Displaced stripes. Match the independent Fourier kernels at fixed M
// while allowing for the different axial discretizations.
const shifted = {wavelength_nm:532,period_nm:700,period_y_nm:420,slices:64,
  layers:[{indices:[[1,1.5,1]],thickness_nm:40},
    {indices:[[1,[1.6,0.02],1]],shift_x_nm:100,thickness_nm:60}]}
for (const [kernel,component] of [[te,1],[tm,0]]) {
  const stack = lattice({...shifted,polarization:component ? [0,1] : [1,0]})
  const ref = kernel({wavelength_nm:532,period_nm:700,harmonics:1,slices:192,
    layers:shifted.layers.map(l => ({ridge_n:l.indices[0][1],groove_n:1,
      thickness_nm:l.thickness_nm,fill:1/3,shift_nm:l.shift_x_nm}))})
  near(stack.R,ref.R,5e-6)
  near(stack.layer_absorption[1],ref.layer_absorption[1],3e-6)
  for (const o of stack.orders.filter(o => o.n===0)) {
    o.t_xy[component].forEach((v,j) => near(v,ref.orders[o.m+1].t[j],8e-5))
  }
}

// Moving both dissimilar maps along y gives the same order phases
// irrespective of the layer-dependent x offsets.
const maps = [{...profile,thickness_nm:40},
  {indices:[[1,1.3],[1,1],[1.2,1]],thickness_nm:60}]
const original = lattice({...geometry,layers:maps})
const translated = lattice({...geometry,layers:maps.map(l =>
  ({...l,shift_y_nm:(l.shift_y_nm??0)+190}))})
near(original.boundary_residual,0,1e-12)
near(original.balance_error,0,1e-12)
for (const [i,o] of original.orders.entries()) {
  const phase = -o.n*pi/2
  o.t_xy.forEach(([a,b],j) => {
    near(translated.orders[i].t_xy[j][0],a*Math.cos(phase)-b*Math.sin(phase),1e-12)
    near(translated.orders[i].t_xy[j][1],a*Math.sin(phase)+b*Math.cos(phase),1e-12)
  })
}
for (const bad of [{indices:[[1]]},{slices:1},{layers:[]},
  {layers:[{...maps[0],period_y_nm:300}]}]) {
  let rejected = false
  try { lattice({...geometry,layers:maps,...bad}) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Invalid stack accepted')
}
