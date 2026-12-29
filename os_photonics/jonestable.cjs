'use strict'

// Reading a serialized table requires no material models or optical solvers.
const schema = 'os-photonics/jones-rt/1'
const delayedSchema = 'os-photonics/jones-rt/2'
const basis = 'local transverse p,s; p = s cross direction; s = +y'
const units = 'sqrt(W) power waves'
const time = 'exp(-iwt)'
const positive = x => Number.isFinite(x) && x>0
const named = s => typeof s==='string' && s.trim()
const matrix = f => [0,1].map(i => [0,1].map(j => f(i,j)))
const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const scale = ([a,b],s) => [a*s,b*s]
const conj = ([a,b]) => [a,-b]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const norm = v => Math.hypot(...v.flat(2))
const diff = (a,b) => matrix((i,j) => sub(a[i][j],b[i][j]))
const gram = A => matrix((i,j) => add(mul(conj(A[0][i]),A[0][j]),mul(conj(A[1][i]),A[1][j])))
const identity = matrix((i,j) => [Number(i===j),0])
const components = ['r','t','loss']

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function axes(w,a) {
  const sorted = (v,valid) => Array.isArray(v) && v.length>=2 &&
    v.every((x,i) => valid(x) && (!i || x>v[i-1]))
  check(sorted(w,positive) && sorted(a,x => Number.isFinite(x) && Math.abs(x)<90),
    'Require increasing nm and signed degree grids, at least two nodes each')
}

function geometry(n,ns,angle_deg) {
  const sx = Math.sin(angle_deg*Math.PI/180)
  function port(x,sign,index) {
    check(1-x*x>1e-14,'Require propagating exterior channels throughout the domain')
    const z = sign*Math.sqrt(1-x*x)
    return {direction:[x,0,z],p_axis:[z,0,-x],s_axis:[0,1,0],index}
  }
  return {input:port(sx,1,n),reflection:port(sx,-1,n),transmission:port(n*sx/ns,1,ns)}
}

function passive(node) {
  for (const key of components) {
    const A = node[key]
    check(Array.isArray(A) && A.length===2 && A.every(row => Array.isArray(row) &&
      row.length===2 && row.every(z => Array.isArray(z) && z.length===2 && z.every(Number.isFinite))),
      'Invalid Jones data')
  }
  const loss = diff(diff(identity,gram(node.r)),gram(node.t))
  const a = loss[0][0][0], b = loss[1][1][0]
  const min = (a+b)/2-Math.hypot((a-b)/2,...loss[0][1])
  check(min>=-1e-9 && norm(diff(loss,node.loss))<=1e-10,'Inconsistent passive node')
}

// Reference slab has the physical stack thickness and conserves transverse k.
// No fitted delay or phase unwrapping is needed, even across integer cycles.
function reference(n,depth,index) {
  if (index===undefined) return null
  check(positive(index),'Require positive transmission_reference_n')
  const cycles = (w,a) => {
    const q2 = index**2-(n*Math.sin(a*Math.PI/180))**2
    const value = depth*Math.sqrt(q2)/w
    check(q2>1e-14*index**2 && Number.isFinite(value) && value<=1e8,
      'Reference slab must propagate with at most 1e8 cycles')
    return value
  }
  function span(w0,w1,a0,a1) {
    const peak = Math.max(a0,Math.min(a1,0))
    return cycles(w0,peak)-Math.min(cycles(w1,a0),cycles(w1,a1))
  }
  return {cycles,span}
}

function rotate(t,cycles) {
  const phase = 2*Math.PI*cycles
  const z = [Math.cos(phase),Math.sin(phase)]
  return matrix((i,j) => mul(t[i][j],z))
}

function interpolate(corners,u,v,ref,w,a) {
  const weights = [(1-u)*(1-v),u*(1-v),(1-u)*v,u*v]
  const values = ref ? corners.map(node => ({...node,t:rotate(node.t,-node.reference_cycles)})) : corners
  const out = Object.fromEntries(components.map(key => [key,matrix((i,j) =>
    values.reduce((s,node,l) => add(s,scale(node[key][i][j],weights[l])),[0,0]))]))
  if (ref) out.t = rotate(out.t,ref.cycles(w,a))
  return out
}

function diagnose(node,floor) {
  const out = {}
  for (const key of ['r','t']) {
    out[key] = matrix((i,j) => {
      const z = node[key][i][j]
      return Math.hypot(...z)<=floor ? null : Math.atan2(z[1],z[0])
    })
  }
  return out
}

function lookup(table,w,a) {
  const {wavelengths_nm:W,angles_deg:A,incident_n:n,substrate_n:ns,reference_planes_nm:planes,
    source,tolerance,phase_floor,nodes,cells} = table
  const index = table.transmission_reference_n
  check(table.schema===(index===undefined ? schema : delayedSchema) && table.kind==='calculated' && table.basis===basis &&
    table.normalization===units && table.time_convention===time && named(source) &&
    positive(n) && positive(ns) && positive(tolerance) && positive(phase_floor) &&
    Array.isArray(planes) && planes.length===2 && planes[0]===0 && Number.isFinite(planes[1]) &&
    planes[1]>=0 && positive(w) && Number.isFinite(a),'Invalid table metadata or query')
  axes(W,A)
  const ref = reference(n,planes[1],index)
  const info = {source,wavelength_nm:w,angle_deg:a,basis,normalization:units,
    time_convention:time,reference_planes_nm:planes}
  if (w<W[0] || w>W.at(-1) || a<A[0] || a>A.at(-1)) return {...info,status:'outside'}
  const i = Math.max(0,W.findIndex(x => x>=w)-1)
  const j = Math.max(0,A.findIndex(x => x>=a)-1)
  const u = (w-W[i])/(W[i+1]-W[i]), v = (a-A[j])/(A[j+1]-A[j])
  const corners = [nodes[j][i],nodes[j][i+1],nodes[j+1][i],nodes[j+1][i+1]]
  corners.forEach((node,l) => {
    check(node.wavelength_nm===W[i+l%2] && node.angle_deg===A[j+(l>>1)],
      'Node coordinates disagree with table axes')
    if (ref) {
      const cycles = ref.cycles(node.wavelength_nm,node.angle_deg)
      check(Number.isFinite(node.reference_cycles) &&
        Math.abs(node.reference_cycles-cycles)<=32*Number.EPSILON*Math.max(1,cycles),
        'Inconsistent reference cycles')
    } else check(node.reference_cycles===undefined,'Unexpected reference cycles')
    passive(node)
  })
  const exact = (u===0 || u===1) && (v===0 || v===1)
  const evidence = exact ? null : cells[j][i]
  if (!exact && (evidence?.status!=='sampled' || !['wavelength','angle','interior'].every(key =>
    Number.isFinite(evidence[key]) && evidence[key]>=0 && evidence[key]<=tolerance))) {
    return {...info,status:'unresolved',evidence}
  }
  const result = interpolate(corners,u,v,exact ? null : ref,w,a)
  const gap = diff(diff(diff(identity,gram(result.r)),gram(result.t)),result.loss)
  const phase_rad = diagnose(result,phase_floor)
  if (evidence) {
    const worst = Math.max(evidence.wavelength,evidence.angle,evidence.interior)
    for (const key of ['r','t']) phase_rad[key] = matrix((i,j) =>
      evidence.weak[key][i][j] || Math.hypot(...result[key][i][j])<=worst ? null : phase_rad[key][i][j])
  }
  return {...info,status:exact ? 'exact_node' : 'interpolated',ports:geometry(n,ns,a),
    ...result,phase_rad,interpolation_gap:gap,evidence}
}

module.exports = function jonestable(input) {
  const {table,wavelength_nm,angle_deg,source,device,wavelengths_nm:W,angles_deg:A,
    transmission_reference_n:index,tolerance=1e-3,phase_floor=1e-8} = input
  if (table!==undefined) {
    check(Object.keys(input).every(k => ['task','table','wavelength_nm','angle_deg'].includes(k)),
      'Use stored basis, planes and limits')
    return lookup(table,wavelength_nm,angle_deg)
  }
  axes(W,A)
  check(named(source) && positive(tolerance) && positive(phase_floor) &&
    W.length*A.length<=1024 && ['film','oblique'].includes(device?.task) &&
    [device.angle_deg,device.wavelength_nm,wavelength_nm,angle_deg].every(x => x===undefined),
    'Provide source, film or oblique device and at most 1024 grid nodes')
  const {incident_n:n=1,substrate_n:ns=1,layers=[]} = device
  check(positive(n) && positive(ns) && Array.isArray(layers),'Use real constant exterior indices')
  const depth = layers.reduce((s,l) => s+l.thickness_nm,0)
  check(Number.isFinite(depth),'Invalid stack depth')
  const ref = reference(n,depth,index)
  if (ref) ref.span(W[0],W.at(-1),A[0],A.at(-1))
  const chain = require('./polarchain.cjs')
  const indexAt = require('./materials.cjs').indexAt
  const cache = new Map()
  function evaluate(wavelength_nm,angle_deg) {
    const id = wavelength_nm+','+angle_deg
    if (cache.has(id)) return cache.get(id)
    const {input:port} = geometry(n,ns,angle_deg)
    const drive = {...port,wavelength_nm,unit:'W',v_convention:'conj_p_s',stokes_W:[1,0,0,0]}
    const resolved = device.task==='film' ? layers : layers.map(l => ({...l,
      n_o:indexAt(l.n_o,wavelength_nm),n_e:indexAt(l.n_e,wavelength_nm)}))
    const model = {...device,incident_n:n,substrate_n:ns,wavelength_nm,angle_deg,layers:resolved}
    const solve = side => chain({source:drive,stages:[{device:model,side}]}).jones
    const r = solve('R'), t = solve('T')
    const node = {wavelength_nm,angle_deg,r,t,loss:diff(diff(identity,gram(r)),gram(t))}
    passive(node)
    if (ref) node.reference_cycles = ref.cycles(wavelength_nm,angle_deg)
    cache.set(id,node)
    return node
  }
  const nodes = A.map(a => W.map(w => evaluate(w,a)))
  const cells = A.slice(1).map((a,j) => W.slice(1).map((w,i) => {
    const corners = [nodes[j][i],nodes[j][i+1],nodes[j+1][i],nodes[j+1][i+1]]
    const tracked = [...corners]
    function probe(u,v) {
      const x = u===1 ? w : W[i]+u*(w-W[i]), y = v===1 ? a : A[j]+v*(a-A[j])
      check((u===0 || u===1 || (x>W[i] && x<w)) && (v===0 || v===1 || (y>A[j] && y<a)),
        'Unresolved holdout coordinates')
      const direct = evaluate(x,y), predicted = interpolate(corners,u,v,ref,x,y)
      tracked.push(direct)
      return Math.max(...components.map(k => norm(diff(direct[k],predicted[k]))))
    }
    // A midpoint can alias an even number of cycles. Test each axis
    // independently at another fraction, distinct from the interior probes.
    const h = (Math.sqrt(5)-1)/2
    const wavelength_midpoint = Math.max(probe(0.5,0),probe(0.5,1))
    const angle_midpoint = Math.max(probe(0,0.5),probe(1,0.5))
    const wavelength = Math.max(wavelength_midpoint,probe(h,0),probe(h,1))
    const angle = Math.max(angle_midpoint,probe(0,h),probe(1,h))
    const interior = Math.max(probe(0.5,0.5),probe(Math.SQRT1_2,1-Math.SQRT1_2))
    const worst = Math.max(wavelength,angle,interior)
    const weak = {}
    for (const key of ['r','t']) weak[key] = matrix((i,j) =>
      tracked.some(o => Math.hypot(...o[key][i][j])<=phase_floor))
    const span = ref ? {reference_span_cycles:ref.span(W[i],w,A[j],a)} : {}
    return {...span,wavelength_midpoint,angle_midpoint,wavelength,angle,interior,weak,status:worst<=tolerance ? 'sampled' : 'unresolved'}
  }))

  const format = ref ? {schema:delayedSchema,transmission_reference_n:index} : {schema}
  return {...format,kind:'calculated',source,device,basis,normalization:units,time_convention:time,
    incident_n:n,substrate_n:ns,reference_planes_nm:[0,depth],
    wavelengths_nm:W,angles_deg:A,tolerance,phase_floor,nodes,cells,evaluations:cache.size}
}
