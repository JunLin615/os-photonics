'use strict'

const te = require('./grating.cjs')
const tm = require('./tm.cjs')

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function levels(values,min,max,name) {
  check(Array.isArray(values) && [2,3].includes(values.length) &&
    values.every((v,i) => Number.isInteger(v) && v>=min && v<=max && (!i || v>values[i-1])),
    'Expected two or three increasing '+name+' levels within solver bounds')
}

function grid({harmonics,slices,layer_slices}) {
  return {harmonics,slices,...(layer_slices ? {layer_slices} : {})}
}

function compare(a,b,power_atol,amplitude_atol) {
  const orders = []
  const fine = new Map(b.orders.map(o => [o.m,o]))
  for (const left of a.orders) {
    const right = fine.get(left.m)
    for (const [side,q,amp,power] of [
      ['front','q_front','r','R'], ['back','q_back','t','T']
    ]) {
      if (left[q][0]===0) continue
      const delta = left[amp].map((x,j) => right[amp][j]-x)
      const power_delta = right[power]-left[power]
      orders.push({m:left.m, side, amplitude_delta:delta, amplitude_change:Math.hypot(...delta),
        power_delta, power_change:Math.abs(power_delta)})
    }
  }
  const R = Math.abs(b.R-a.R), T = Math.abs(b.T-a.T), A = Math.abs(b.A-a.A)
  const layer_changes = (a.layer_absorption ?? [a.A]).map((v,i) =>
    Math.abs((b.layer_absorption ?? [b.A])[i]-v))
  const max_power_change = Math.max(R,T,A,...layer_changes,...orders.map(o => o.power_change))
  const max_amplitude_change = Math.max(...orders.map(o => o.amplitude_change))
  check(Number.isFinite(max_amplitude_change), 'Unresolved amplitudes')
  return {from:grid(a),to:grid(b),orders,layer_changes,total_changes:{R,T,A},max_power_change,
    max_amplitude_change,within_limits:max_power_change<=power_atol &&
      max_amplitude_change<=amplitude_atol}
}

// Bound exterior order coverage independently of the retained spectrum.
// The outermost grazing/propagating order occurs on the wider index cone.
function coverage({wavelength_nm,period_nm,incident_n=1,substrate_n=1,angle_deg=0}) {
  const sx = incident_n*Math.sin(angle_deg*Math.PI/180)
  const period = period_nm/wavelength_nm
  const edge = (Math.max(incident_n,substrate_n)+Math.abs(sx))*period
  check(Number.isSafeInteger(Math.floor(edge)), 'Exterior order count unresolved')
  const nearInteger = v => Math.abs(v-Math.round(v))<=64*Number.EPSILON*Math.max(1,Math.abs(v))
  const cutoff = [incident_n,substrate_n].some(n =>
    nearInteger((n-sx)*period) || nearInteger((-n-sx)*period))
  return {outer_order:nearInteger(edge) ? Math.round(edge) : Math.floor(edge),cutoff}
}

module.exports = function convergence({device,harmonics,slices,power_atol,amplitude_atol}) {
  check(device && typeof device==='object' && !Array.isArray(device),'Expected a grating device')
  check(!('harmonics' in device || 'slices' in device || 'fields' in device),
    'Set refinement grids at the top level and omit fields')
  levels(harmonics,0,16,'harmonics')
  levels(slices,1,1024,'slices')
  check([power_atol,amplitude_atol].every(v => Number.isFinite(v) && v>=0),
    'Specify nonnegative absolute power and complex amplitude tolerances')
  const M = harmonics.at(-1), N = slices.at(-1)
  const issues = []
  if (harmonics.length<3 || slices.length<3) issues.push('single_refinement')
  const envelope = coverage(device)
  if (envelope.cutoff) issues.push('exterior_cutoff')
  if (harmonics[0]<envelope.outer_order) issues.push('incomplete_order_coverage')
  if (M<=envelope.outer_order) issues.push('no_evanescent_margin')

  function study(kernel) {
    const run = (m,n) => kernel({...device,harmonics:m,slices:n,fields:false})
    const finest = run(M,N)
    const horizontal = harmonics.map(m => m===M ? finest : run(m,N))
    const axial = slices.map(n => n===N ? finest : run(M,n))
    const changes = runs => runs.slice(1).map((r,i) =>
      compare(runs[i],r,power_atol,amplitude_atol))
    const fourier_changes = changes(horizontal)
    const axial_changes = changes(axial)
    const grids = [...horizontal,...axial.slice(0,-1)].map(r => ({
      ...grid(r), layer_absorption:r.layer_absorption ?? [r.A], R:r.R,T:r.T,A:r.A,balance_error:r.balance_error
    }))
    const reasons = issues.slice()
    // Reject axial grids that cannot represent even two samples per
    // shortest bulk wavelength in the real-index materials present.
    const real = n => Array.isArray(n) ? n[0] : n
    const undersampled_layers = [], unrefined_layers = []
    const profiles = device.layers ?? [device]
    profiles.forEach((p,i) => {
      const nmax = Math.max(p.fill>0 ? real(p.ridge_n) : 0,
        p.fill<1 ? real(p.groove_n) : 0)
      const counts = axial.map(r => r.layer_slices?.[i] ?? r.slices)
      if (counts.some(n => 2*nmax*p.thickness_nm>=n*device.wavelength_nm))
        undersampled_layers.push(i)
      if (counts.some((n,j) => j>0 && n<=counts[j-1])) unrefined_layers.push(i)
    })
    if (undersampled_layers.length) reasons.push('axial_undersampling')
    if (unrefined_layers.length) reasons.push('layer_not_refined')
    if (grids.some(g => Math.abs(g.balance_error)>power_atol)) reasons.push('power_imbalance')
    if (grids.some(g => Math.min(g.R,g.T,g.A,...g.layer_absorption)<-power_atol)) reasons.push('nonpassive_result')
    if (!fourier_changes.every(c => c.within_limits)) reasons.push('fourier_changes')
    if (!axial_changes.every(c => c.within_limits)) reasons.push('axial_changes')
    return {grids,undersampled_layers,unrefined_layers,fourier_changes,axial_changes,finest,reasons,
      status:reasons.length ? 'unresolved' : 'sampled_changes_within_limits'}
  }
  return {power_atol,amplitude_atol,...envelope,TE:study(te),TM:study(tm)}
}
