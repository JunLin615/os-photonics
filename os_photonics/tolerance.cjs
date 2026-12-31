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
  const {layers:front,back_layers=[],samples,layer_radius_nm,step_nm=0.1, power_atol=1e-12, allowed_materials, limits={}, scenarios=[]} = input
  const plate=input.substrate_thickness_nm!==undefined
  check(Array.isArray(front) && Array.isArray(back_layers) && front.length+back_layers.length>0,
    'Expected at least one coating layer')
  check(plate || ['back_layers','exit_n','coherence','alpha_power_m_inv'].every(k=>input[k]===undefined),
    'Rear fields require a finite substrate')
  const layers=front.concat(back_layers)
  const run=plate?require('./backside.cjs'):film
  const rows=samples??[{wavelength_nm:input.wavelength_nm,angle_deg:input.angle_deg??0,
    polarization:input.polarization,weight:1}]
  check(Array.isArray(rows)&&rows.length>0&&rows.every(r=>Number.isFinite(r.weight)&&r.weight>0&&
    Number.isFinite(r.angle_deg)&&Number.isFinite(r.wavelength_nm)&&['s','p'].includes(r.polarization)&&
    (plate||r.coherence===undefined)), 'Specify weighted optical samples')
  const totalWeight=rows.reduce((s,r)=>s+r.weight,0)
  check(Number.isFinite(totalWeight),'Invalid sample sum')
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
  function evaluate(t,record) {
    const all=layers.map((l,i)=>({...l,thickness_nm:t[i]}))
    const stack={...input,layers:all.slice(0,front.length),back_layers:all.slice(front.length)}
    const mean=powers(()=>0)
    for(const {wavelength_nm,angle_deg,polarization,weight,coherence=input.coherence} of rows) {
      const value=run({...stack,wavelength_nm,angle_deg,polarization,coherence})
      check(Math.abs(value.balance_error)<1e-8,'Power imbalance')
      if(record) {
        record.values.push(value[input.transport.quantity])
        const m=input.transport.monitor
        if(m!==undefined) {
          const probe=run({...stack,wavelength_nm:m.wavelength_nm,angle_deg,polarization,coherence})
          check(Math.abs(probe.balance_error)<1e-8,'Monitor imbalance')
          record.probe.push(probe[m.quantity])
        }
      }
      for(const k of channels) mean[k]+=value[k]*(weight/totalWeight)
    }
    return mean
  }
  function assess(t,record) {
    const response = evaluate(t,record)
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
  // With many angular or spectral samples, differentiate the weighted
  // mean before choosing a signed manufacturing offset.
  function analytic() {
    const compile=require(plate?'./plateslope.cjs':'./lossslope.cjs')
    const result=d.map((_,layer)=>({layer,stencil:'analytic',slope_per_nm:powers(()=>0)}))
    for(const row of rows) for(const k of ['R','T']) {
      const {gradient}=compile(input,row,k)(d)
      result.forEach((r,i)=>{r.slope_per_nm[k]+=gradient[i]*(row.weight/totalWeight)})
    }
    for(const {slope_per_nm:g} of result) g.A=-g.R-g.T
    return result
  }
  const sensitivities = samples!==undefined?analytic():d.map((_,i) => sensitivity(d,i,step_nm,nominal,evaluate))
  function offsets(s) {
    if (s.material_relative!==undefined) {
      const {deposit}=require('./process_case.cjs')(layers,s)
      return d.map((x,i)=>deposit(x,i)-x)
    }
    const {relative=0,delta_nm=d.map(() => 0)}=s
    check(Number.isFinite(relative) && Array.isArray(delta_nm) && delta_nm.length===d.length &&
      delta_nm.every(Number.isFinite), 'Expected finite relative and one delta_nm per layer')
    return d.map((x,i) => x*relative+delta_nm[i])
  }

  check(Array.isArray(scenarios), 'Expected scenarios array')
  if(input.footprint!==undefined) check(scenarios.length&&scenarios.every(s=>s.points!==undefined),
    'Footprint requires explicit sites')
  if(input.transport!==undefined) check(input.transport&&input.footprint===undefined&&
    samples&&scenarios.length&&scenarios.every(s=>Array.isArray(s.points)&&
    s.points.length+rows.length<=80),'Transport needs explicit sites and samples, at most 80 combined')
  const ids = new Set()
  const results = scenarios.map(s => {
    check(named(s.id) && !ids.has(s.id), 'Expected unique scenario id')
    ids.add(s.id)
    const shared = offsets(s)
    const {points=[{x_mm:0,y_mm:0}]} = s
    check(Array.isArray(points) && points.length>0, 'Expected nonempty points')
    const matrix=input.transport?points.map(()=>({values:[],probe:[]})):null
    const samples = points.map((p,i) => {
      const {x_mm,y_mm,weight=1} = p
      check([x_mm,y_mm,weight].every(Number.isFinite) && weight>0, 'Invalid coordinate or weight')
      const local = offsets(p)
      const t = d.map((x,i) => x+shared[i]+local[i])
      return {x_mm,y_mm,weight, ...assess(t,matrix?.[i])}
    })
    const total = samples.reduce((sum,p) => sum+p.weight,0)
    check(Number.isFinite(total), 'Invalid total weight')
    const mean = powers(k => samples.reduce((sum,p) => sum+p[k]*(p.weight/total),0))
    const minimum = powers(k => samples.reduce((v,p) => Math.min(v,p[k]),Infinity))
    const maximum = powers(k => samples.reduce((v,p) => Math.max(v,p[k]),-Infinity))
    const pass_fraction = samples.reduce((s,p) => s+(p.pass ? p.weight/total : 0),0)
    const area=input.footprint===undefined?{}:{
      footprint:require('./batchfootprint.cjs')(input,layers,rows,totalWeight,samples,power_atol)}
    if(matrix) area.transport=require('./raytransport.cjs')(input.transport,
      samples.map(p=>p.weight/total),rows.map(r=>r.weight/totalWeight),matrix.map(r=>r.values),matrix.map(r=>r.probe),samples)
    return {...area,id:s.id,mean,minimum,maximum,pass_fraction,pass:samples.every(p => p.pass),samples}
  })
  let challenges
  if (layer_radius_nm!==undefined) {
    check(Array.isArray(layer_radius_nm)&&layer_radius_nm.length===layers.length&&
      d.every((v,i)=>Number.isFinite(layer_radius_nm[i])&&layer_radius_nm[i]>=0&&
        layer_radius_nm[i]<=v),'Expected feasible absolute radii')
    challenges=powers(k=>{
      const offsets=sensitivities.map(({slope_per_nm:g},i)=>Math.sign(g[k])*layer_radius_nm[i])
      const linear_change=offsets.reduce((s,v,i)=>s+v*sensitivities[i].slope_per_nm[k],0)
      return {linear_change,minus:assess(d.map((x,i)=>x-offsets[i])),
        plus:assess(d.map((x,i)=>x+offsets[i]))}
    })
  }
  return {power_atol,nominal,sensitivities,scenarios:results,...(challenges?{challenges}:{})}
}
