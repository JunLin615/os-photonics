'use strict'

const yee = require('../os_photonics/yee.cjs')
const film = require('../os_photonics/film.cjs')
function near(x,y,tol) {
  if (!(Math.abs(x-y)<=tol)) throw new Error('Got '+x+', expected '+y)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected time-domain diagnostics')
}
const base = {wavelength_nm:600,spacing_nm:20}
const uniform = yee({...base,layers:[{n:1,thickness_nm:100}]})
near(uniform.R,0,1e-20)
near(uniform.t[0],0.5,0.001)
near(uniform.t[1],Math.sqrt(3)/2,0.001)

// Air / n=1.5 quarter wave / air. Both signs and the reference planes matter.
const layer = {n:1.5,thickness_nm:100}
const quarter = yee({...base,layers:[layer]})
check(quarter.status==='within_limits')
for (const g of [quarter,quarter.coarse]) {
  check(g.earliest_boundary_step>g.steps && g.tail_relative<1e-7)
  near(g.window_change.t,0,1e-8)
}
for (const [key,target] of [['r',[-5/13,0]],['t',[0,12/13]]]) {
  const error = g => Math.hypot(g[key][0]-target[0],g[key][1]-target[1])
  near(error(quarter),0,0.002)
  near(error(quarter.coarse)/error(quarter),4,0.15)
}
near(quarter.R,25/169,0.002)
near(quarter.T,144/169,0.002)

const model = {...base,incident_n:1.1,substrate_n:1.3,layers:[layer,{n:2,thickness_nm:60}]}
const transient = yee({...model,tolerance:0.001})
const exact = film({...model,polarization:'s'})
for (const key of ['r','t']) {
  for (let j=0; j<2; j++) near(transient[key][j],exact[key][j],0.003)
}
for (const key of ['R','T']) near(transient[key],exact[key],0.001)
near(transient.discrete_balance_error,0,1e-9)
check(transient.reasons.includes('grid') && transient.status==='unresolved')

const short = yee({...base,cycles:12,layers:[{n:2,thickness_nm:1560}]})
check(short.reasons.includes('short_transit_window') && short.reasons.includes('fine_window'))
for (const bad of [{angle_deg:10},{courant:1.1},{spacing_nm:1},
  {layers:[{n:[1,0.1],thickness_nm:100}]},{layers:[{n:1.5,thickness_nm:95}]}]) {
  let rejected = false
  try { yee({...base,...bad}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}

// Independent single-frequency comparison. The film power loss is a
// difference of boundary fluxes, while Yee integrates cell Joule heating.
const conductor = {...base,substrate_n:1.3,layers:[
  {...layer,sigma_S_m:5000},{n:2,thickness_nm:60,sigma_S_m:2200}]}
const ohmic = yee(conductor)
const optical = film({...conductor,polarization:'p',layers:ohmic.equivalent_layers})
check(ohmic.status==='within_limits')
for (const [i,l] of conductor.layers.entries()) {
  const [a,b] = ohmic.equivalent_layers[i].n
  near(a*a-b*b,l.n*l.n,1e-12)
  near(2*a*b,l.sigma_S_m*base.wavelength_nm*1e-9*376.73031/(2*Math.PI),1e-8)
  const target = optical.fields[i].A
  near(ohmic.layer_absorption[i],target,0.0006)
  near(ohmic.window_change.layer_absorption[i],0,1e-8)
  check(ohmic.grid_change.layer_absorption[i]>0.0001)
  check(Math.abs(ohmic.layer_absorption[i]-target) <
    Math.abs(ohmic.coarse.layer_absorption[i]-target)/3)
}
for (const key of ['r','t']) {
  for (let j=0; j<2; j++) near(ohmic[key][j],optical[key][j],0.003)
}
for (const key of ['R','T','A']) near(ohmic[key],optical[key],0.001)
near(ohmic.discrete_balance_error,0,1e-9)
near(ohmic.A,ohmic.layer_absorption.reduce((s,v) => s+v,0),1e-14)
near(quarter.A,0,0)
near(yee({...base,layers:[{...layer,sigma_S_m:0}]}).R,quarter.R,0)
for (const sigma_S_m of [-1,Infinity,null]) {
  let rejected = false
  try { yee({...base,layers:[{...layer,sigma_S_m}]}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}
