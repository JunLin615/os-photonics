'use strict'

const solve = require('../os_photonics/vectororders.cjs')
const film = require('../os_photonics/film.cjs')
const beam = require('../os_photonics/orderbeam.cjs')
const lattice = require('../os_photonics/lattice.cjs')

function near(x,y,tol=1e-11) {
  if (!(Math.abs(x-y)<=tol)) throw new Error('Got '+x+', expected '+y)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected vector order response')
}
const base = {wavelength_nm:532,period_nm:700,period_y_nm:420,thickness_nm:100,
  angle_deg:12,stokes:[1,0.2,0.3,-0.4],harmonics:1,slices:80}

// In a coplanar stripe, independently solved scalar TE and TM channels
// have the same phase planes as the vector grating.
const stripe = solve({...base,indices:[[1,1.5,1]]})
const scalar = beam({...base,fill:1/3,ridge_n:1.5,groove_n:1,slices:192,
  cone:{axis:[0,0,1],na:1}})
for (const o of stripe.orders) {
  const ref = scalar.orders.find(r => r.side===o.side && r.m===o.m)
  check(o.n===0)
  for (let j=0; j<2; j++) {
    near(o.jones[0][0][j],ref.jones.p[j],1e-4)
    near(o.jones[1][1][j],ref.jones.s[j],1e-4)
    near(o.jones[1][0][j],0)
    near(o.jones[0][1][j],0)
  }
  o.stokes.forEach((v,j) => near(v,ref.stokes[j],1e-4))
}

// Lossy oblique film at a nonzero azimuth. Reflection flips local p.
const slab = {...base,period_nm:200,period_y_nm:210,substrate_n:1.3,azimuth_deg:37,
  angle_deg:23,indices:[[[1.5,0.03]]],harmonics:0,slices:112}
const uniform = solve(slab)
for (const [i,polarization] of ['p','s'].entries()) {
  const ref = film({...slab,polarization,layers:[{n:[1.5,0.03],thickness_nm:100}]})
  for (const o of uniform.orders) {
    const front = o.side==='R'
    const c = uniform.incident.direction[2], z = o.direction[2]
    const f = Math.sqrt((front ? 1 : slab.substrate_n)*Math.abs(z)/c)*(i ? 1 : c/z)
    const amplitude = front ? ref.r : ref.t
    amplitude.forEach((v,j) => near(o.jones[i][i][j],f*v,5e-5))
  }
}

// An elliptic state not among the four probes and its incoherent mixture
// with pure s. Compare each predicted order and layer to direct drives.
const device = {wavelength_nm:532,period_nm:700,period_y_nm:650,slices:16,
  angle_deg:22,azimuth_deg:31,layers:[
    {thickness_nm:40,indices:[[[1.5,0.03],1,1],[1,1.5,1],[1,1,1]]},
    {thickness_nm:60,indices:[[1,[1.3,0.05]],[1.2,1]],shift_x_nm:40}]}
const weight = 0.7
// Jones vector (1,0.6+0.8i)/sqrt(2).
const mixed = solve({...device,stokes:[1,weight-1,0.6*weight,0.8*weight]})
const {p_axis:p,s_axis:s} = mixed.incident
const pure = lattice({...device,polarization:[0,1].map(i => [p[i]+0.6*s[i],0.8*s[i]])})
const orth = lattice({...device,polarization:s.slice(0,2)})
const mix = (x,y) => weight*x+(1-weight)*y
mixed.balance_row.forEach(v => near(v,0))
mixed.layer_absorption.forEach((v,i) =>
  near(v,mix(pure.layer_absorption[i],orth.layer_absorption[i])))
check(mixed.absorption_rows.some(r => Math.abs(r[3])>1e-6))
check(mixed.orders.some(o => Math.hypot(...o.jones[0][1])>0.01))
for (const o of mixed.orders) {
  const i = pure.orders.findIndex(t => t.m===o.m && t.n===o.n)
  near(o.power,mix(pure.orders[i][o.side],orth.orders[i][o.side]))
  check(Math.hypot(...o.stokes.slice(1))<=o.power+1e-12)
  const [a,b,c] = o.p_axis, [d,e] = o.s_axis
  const u = [-c*e,c*d,a*e-b*d]
  u.forEach((v,j) => near(v,o.direction[j]))
}
for (const bad of [{stokes:[1,0,1,1]},{harmonics:0},{polarization:[1,0]}]) {
  let rejected = false
  try { solve({...device,...bad}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}
