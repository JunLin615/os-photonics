'use strict'

const film = require('./film.cjs')
const channels = ['R','T','A']
const powers = fn => Object.fromEntries(channels.map(key => [key,fn(key)]))
const named = id => typeof id === 'string' && id.trim().length>0

function check(ok, message) {
  if (!ok) throw new RangeError(message)
}

function interval(pair, name, lower, upper) {
  check(Array.isArray(pair) && pair.length===2 && pair.every(Number.isFinite) &&
    lower<=pair[0] && pair[0]<=pair[1] && pair[1]<=upper, 'Invalid interval for '+name)
}

function outside(x,[lo,hi]) {
  return x<lo || x>hi
}

// Local optical derivatives. Manufacturing limits are assessed separately
// so the slope remains meaningful at a process boundary.
function sensitivity(d, i, h, nominal, evaluate) {
  const centered = d[i]>=h
  function sample(offset) {
    const t = d.slice()
    t[i] += offset
    check(Number.isFinite(t[i]) && t[i]!==d[i], 'Unresolved thickness step')
    return evaluate(t)
  }
  function stencil(step) {
    const positive = sample(step)
    const other = sample(centered ? -step : 2*step)
    return {
      slope: powers(k => centered ? (positive[k]-other[k])/(2*step)
        : (4*positive[k]-other[k]-3*nominal[k])/(2*step)),
      curvature: powers(k => (centered ? positive[k]+other[k]-2*nominal[k]
        : other[k]-2*positive[k]+nominal[k])/(step*step))
    }
  }
  const coarse = stencil(h)
  const fine = stencil(h/2)
  check([coarse.slope,fine.slope,fine.curvature].every(obj =>
    Object.values(obj).every(Number.isFinite)), 'Unresolved derivative, change step_nm')
  return {layer:i, stencil:centered ? 'central' : 'forward', step_nm:h/2,
    slope_per_nm:fine.slope, curvature_per_nm2:fine.curvature,
    slope_change_per_nm:powers(k => Math.abs(fine.slope[k]-coarse.slope[k]))}
}

module.exports = function tolerance(input) {
  const {layers, step_nm=0.1, power_atol=1e-12, allowed_materials, limits={}, scenarios=[]} = input
  check(Array.isArray(layers) && layers.length>0, 'Provide at least one film layer')
  check(Number.isFinite(step_nm) && step_nm>0, 'Positive step_nm required')
  check(Number.isFinite(power_atol) && power_atol>=0, 'Invalid power_atol')
  check(limits && typeof limits==='object' && !Array.isArray(limits), 'Expected limits object')
  for (const [k,bounds] of Object.entries(limits)) {
    check(channels.includes(k), 'Only R,T,A power limits supported')
    interval(bounds,k,0,1)
  }
  if (allowed_materials!==undefined) {
    check(Array.isArray(allowed_materials) && allowed_materials.every(named)
      && layers.every(l => named(l.material_id)), 'Material IDs required for allowlist')
  }
  const d = layers.map(l => {
    if (l.bounds_nm!==undefined) interval(l.bounds_nm,'bounds_nm',0,Infinity)
    return l.thickness_nm
  })
  function evaluate(t) {
    const value = film({...input,layers:layers.map((l,i) => ({...l,thickness_nm:t[i]}))})
    return powers(k => value[k])
  }
  function assess(t) {
    const response = evaluate(t)
    const violations = []
    layers.forEach((l,i) => {
      if (allowed_materials && !allowed_materials.includes(l.material_id)) {
        violations.push({layer:i, reason:'material_id'})
      }
      if (l.bounds_nm && outside(t[i],l.bounds_nm)) {
        violations.push({layer:i, reason:'thickness_nm'})
      }
    })
    for (const [k,bounds] of Object.entries(limits)) {
      if (outside(response[k],[bounds[0]-power_atol,bounds[1]+power_atol])) violations.push({reason:k})
    }
    return {thickness_nm:t, ...response, violations, pass:violations.length===0}
  }

  const nominal = assess(d)
  const sensitivities = d.map((_,i) => sensitivity(d,i,step_nm,nominal,evaluate))
  function offsets({relative=0,delta_nm=d.map(() => 0)}) {
    check(Number.isFinite(relative) && Array.isArray(delta_nm) && delta_nm.length===d.length &&
      delta_nm.every(Number.isFinite), 'Expected finite relative and one delta_nm per layer')
    return d.map((x,i) => x*relative+delta_nm[i])
  }

  check(Array.isArray(scenarios), 'Expected scenarios array')
  const ids = new Set()
  const results = scenarios.map(s => {
    check(named(s.id) && !ids.has(s.id), 'Expected unique scenario id')
    ids.add(s.id)
    const shared = offsets(s)
    const {points=[{x_mm:0,y_mm:0}]} = s
    check(Array.isArray(points) && points.length>0, 'Expected nonempty points')
    const samples = points.map(p => {
      const {x_mm,y_mm,weight=1} = p
      check([x_mm,y_mm,weight].every(Number.isFinite) && weight>0, 'Invalid coordinate or weight')
      const local = offsets(p)
      const t = d.map((x,i) => x+shared[i]+local[i])
      return {x_mm,y_mm,weight, ...assess(t)}
    })
    const total = samples.reduce((sum,p) => sum+p.weight,0)
    check(Number.isFinite(total), 'Invalid total weight')
    const mean = powers(k => samples.reduce((sum,p) => sum+p[k]*(p.weight/total),0))
    const minimum = powers(k => samples.reduce((v,p) => Math.min(v,p[k]),Infinity))
    const maximum = powers(k => samples.reduce((v,p) => Math.max(v,p[k]),-Infinity))
    const pass_fraction = samples.reduce((s,p) => s+(p.pass ? p.weight/total : 0),0)
    return {id:s.id,mean,minimum,maximum,pass_fraction,pass:samples.every(p => p.pass),samples}
  })
  return {power_atol,nominal,sensitivities,scenarios:results}
}
