'use strict'

const convergence = require('../os_photonics/convergence.cjs')
const grating = require('../os_photonics/grating.cjs')
const device = {wavelength_nm:532,period_nm:800,thickness_nm:180,
  fill:0.5,ridge_n:1.8,groove_n:1,substrate_n:1.5,angle_deg:12}
const run = changes => convergence({device,harmonics:[2,3,4],slices:[12,24,48],
  power_atol:1,amplitude_atol:1,...changes})

function check(ok) {
  if (!ok) throw new Error('Unexpected convergence result')
}
function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}

// At 12 degrees only -2 propagates among the second orders in glass,
// and neither second order propagates in air. Compare signed m, not array offset.
const study = run({})
check(study.outer_order===2 && study.TE.grids.length===5)
for (const pol of [study.TE,study.TM]) {
  check(pol.status==='sampled_changes_within_limits')
  const orders = pol.fourier_changes[0].orders
  check(orders.length===7 && orders[0].m===-2 && orders[0].side==='back')
  check(!orders.some(o => o.m===2))
  check(pol.axial_changes.every(c => c.from.harmonics===4 && c.to.harmonics===4))
  check(pol.fourier_changes.every(c => c.from.slices===48 && c.to.slices===48))
}
const a = grating({...device,harmonics:2,slices:48}).orders[0]
const b = grating({...device,harmonics:3,slices:48}).orders[1]
const delta = study.TE.fourier_changes[0].orders[0]
near(delta.power_delta,b.T-a.T,1e-14)
near(delta.amplitude_change,Math.hypot(b.t[0]-a.t[0],b.t[1]-a.t[1]),1e-14)

// Uniform air slab: tiny reflected power can coexist with transmission
// phase error. Check a known exact amplitude and second-order convergence.
const air = run({device:{...device,ridge_n:1,substrate_n:1,angle_deg:0,
  thickness_nm:133,period_nm:400},harmonics:[0,1,2],slices:[10,20,40],
  power_atol:1e-4,amplitude_atol:1e-6})
for (const pol of [air.TE,air.TM]) {
  check(pol.reasons.includes('axial_changes'))
  const [coarse,fine] = pol.axial_changes
  check(coarse.max_power_change<1e-4 && coarse.max_amplitude_change>1e-6)
  near(coarse.max_amplitude_change/fine.max_amplitude_change,4,0.1)
  near(pol.finest.orders[2].t[1],1,1e-6)
}

for (const [changes,reason] of [
  [{harmonics:[2,3]},'single_refinement'],
  [{harmonics:[0,1,2]},'no_evanescent_margin'],
  [{harmonics:[1,2,3]},'incomplete_order_coverage'],
  [{device:{...device,period_nm:532,angle_deg:0}},'exterior_cutoff'],
  [{slices:[1,4,8]},'axial_undersampling']
]) {
  const result = run(changes)
  for (const pol of [result.TE,result.TM]) {
    check(pol.status==='unresolved' && pol.reasons.includes(reason))
  }
}
for (const changes of [{harmonics:[2,2,4]},{slices:[8]},{amplitude_atol:-1}]) {
  let rejected = false
  try { run(changes) } catch (err) { rejected = err instanceof RangeError }
  check(rejected)
}

// Interface rounding can leave a thin film at one cell while global N doubles.
const profile = {thickness_nm:90,fill:0.5,ridge_n:[1.8,0.02],groove_n:1}
const stacked = layers => run({device:{wavelength_nm:532,period_nm:800,layers}})
const normal = stacked([profile,{...profile,shift_nm:200}])
const uneven = stacked([{...profile,thickness_nm:1},{...profile,thickness_nm:1800}])
for (const key of ['TE','TM']) {
  const pol = normal[key]
  check(pol.status==='sampled_changes_within_limits')
  const c = pol.axial_changes[1]
  check(c.from.layer_slices.join()==='12,12' && c.to.layer_slices.join()==='24,24')
  for (const i of [0,1]) {
    near(c.layer_changes[i],Math.abs(pol.grids.at(-1).layer_absorption[i]-
      pol.finest.layer_absorption[i]),1e-14)
    check(c.max_power_change>=c.layer_changes[i])
  }
  check(uneven[key].unrefined_layers.join()==='0')
  check(uneven[key].undersampled_layers.join()==='1')
  check(uneven[key].reasons.includes('layer_not_refined'))
  check(uneven[key].reasons.includes('axial_undersampling'))
}
