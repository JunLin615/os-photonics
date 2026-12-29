'use strict'

const {indexAt} = require('./materials.cjs')
const film = require('./film.cjs')
const grating = require('./grating.cjs')
const tm = require('./tm.cjs')

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// Resolve both solvers at exactly the same wavelength. Never average
// distinct materials to manufacture a planar reference for a grating.
function uniformLayer(layer,wavelength_nm) {
  const {n,thickness_nm,shift_nm=0} = layer
  check(Number.isFinite(thickness_nm) && thickness_nm>0,'Require positive layer thickness_nm')
  check(Number.isFinite(shift_nm),'Require finite shift_nm')
  check(layer.slices===undefined && layer.period_nm===undefined,
    'Specify period_nm and slices at the top level')
  let ridge_n, groove_n, fill
  if (n!==undefined) {
    check([layer.fill,layer.ridge_n,layer.groove_n].every(v => v===undefined),
      'Choose n or a binary profile for each layer')
    ridge_n = groove_n = indexAt(n,wavelength_nm)
    fill = 0.5
  } else {
    fill = layer.fill
    check(Number.isFinite(fill) && fill>=0 && fill<=1,'Expected fill between 0 and 1')
    ridge_n = indexAt(layer.ridge_n,wavelength_nm)
    groove_n = indexAt(layer.groove_n,wavelength_nm)
    check(fill===0 || fill===1 || ridge_n.every((v,i) => v===groove_n[i]),
      'Modulated layer has no uniform-film reference')
  }
  return {ridge_n,groove_n,fill,thickness_nm,shift_nm}
}

function amplitude(value,reference,floor) {
  const delta = value.map((x,i) => x-reference[i])
  const [x,y] = value, [a,b] = reference
  const phase_rad = Math.min(Math.hypot(x,y),Math.hypot(a,b))<=floor ? null :
    Math.atan2(y*a-x*b,x*a+y*b)
  return {delta,absolute:Math.hypot(...delta),phase_rad}
}

function powers({R,T,A,balance_error,layer_absorption}) {
  return {R,T,A,balance_error,layer_absorption}
}

module.exports = function stackcheck({
  wavelength_nm,period_nm,incident_n=1,substrate_n=1,angle_deg=0,layers,
  slices=[32,64,128],harmonics=1,phase_floor=1e-12
}) {
  check([wavelength_nm,period_nm,incident_n,substrate_n].every(v => Number.isFinite(v) && v>0),
    'Expected positive lengths and real positive exterior indices')
  check(Array.isArray(layers) && layers.length>0,'Expected layers in incident order')
  check(Number.isFinite(phase_floor) && phase_floor>=0,'Expected nonnegative phase_floor')
  check(Array.isArray(slices) && slices.length>0 && slices.every((v,i) =>
    Number.isInteger(v) && v>=layers.length && v<=1024 && (!i || v>slices[i-1])),
    'Require increasing slice totals between layer count and 1024')
  check(Number.isInteger(harmonics) && harmonics>=0 && harmonics<=16,'Expected harmonics in [0,16]')
  const profiles = layers.map(l => uniformLayer(l,wavelength_nm))
  const planar = profiles.map(({ridge_n,groove_n,fill,thickness_nm}) =>
    ({n:fill===0 ? groove_n : ridge_n,thickness_nm}))
  const setup = {wavelength_nm,incident_n,substrate_n,angle_deg}

  function study(kernel,polarization) {
    const exact = film({...setup,layers:planar,polarization})
    const reference = {...powers(exact),r:exact.r,t:exact.t,
      layer_absorption:exact.fields.map(f => f.A)}
    const grids = slices.map(count => {
      const result = kernel({...setup,period_nm,layers:profiles,harmonics,slices:count})
      const {r,t} = result.orders[harmonics]
      const layer_delta = result.layer_absorption.map((a,i) => a-reference.layer_absorption[i])
      const offAxis = result.orders.filter(o => o.m!==0)
      const nonzero_order_max = offAxis.length ?
        Math.max(...offAxis.map(o => Math.max(Math.hypot(...o.r),Math.hypot(...o.t)))) : null
      const errors = {
        r:amplitude(r,reference.r,phase_floor), t:amplitude(t,reference.t,phase_floor),
        R:result.R-reference.R,T:result.T-reference.T,A:result.A-reference.A,
        layer_absorption:layer_delta,max_layer_absolute:Math.max(...layer_delta.map(Math.abs))
      }
      const step_kz = exact.fields.map(({q},i) =>
        2*Math.PI*Math.hypot(...q)*planar[i].thickness_nm/(wavelength_nm*result.layer_slices[i]))
      return {...powers(result),slices:count,layer_slices:result.layer_slices,
        step_kz,r,t,nonzero_order_max,errors}
    })
    return {polarization,reference,grids}
  }

  return {harmonics,phase_floor,reference_planes_nm:[0,planar.reduce((v,l) => v+l.thickness_nm,0)],
    resolved_indices:planar.map(l => l.n),TE:study(grating,'s'),TM:study(tm,'p')}
}
