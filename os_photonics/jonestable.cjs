'use strict'

// Reading a serialized table requires no material models or optical solvers.
const schema = 'os-photonics/jones-rt/1'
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

function interpolate(corners,u,v) {
  const weights = [(1-u)*(1-v),u*(1-v),(1-u)*v,u*v]
  return Object.fromEntries(components.map(key => [key,matrix((i,j) =>
    corners.reduce((s,node,l) => add(s,scale(node[key][i][j],weights[l])),[0,0]))]))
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
  check(table.schema===schema && table.kind==='calculated' && table.basis===basis &&
    table.normalization===units && table.time_convention===time && named(source) &&
    positive(n) && positive(ns) && positive(tolerance) && positive(phase_floor) &&
    Array.isArray(planes) && planes.length===2 && planes[0]===0 && Number.isFinite(planes[1]) &&
    planes[1]>=0 && positive(w) && Number.isFinite(a),'Invalid table metadata or query')
  axes(W,A)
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
    passive(node)
  })
  const exact = (u===0 || u===1) && (v===0 || v===1)
  const evidence = exact ? null : cells[j][i]
  if (!exact && (evidence?.status!=='sampled' || !['wavelength','angle','interior'].every(key =>
    Number.isFinite(evidence[key]) && evidence[key]>=0 && evidence[key]<=tolerance))) {
    return {...info,status:'unresolved',evidence}
  }
  const result = interpolate(corners,u,v)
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
    tolerance=1e-3,phase_floor=1e-8} = input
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
      const direct = evaluate(x,y), predicted = interpolate(corners,u,v)
      tracked.push(direct)
      return Math.max(...components.map(k => norm(diff(direct[k],predicted[k]))))
    }
    const wavelength = Math.max(probe(0.5,0),probe(0.5,1))
    const angle = Math.max(probe(0,0.5),probe(1,0.5))
    const interior = Math.max(probe(0.5,0.5),probe(Math.SQRT1_2,1-Math.SQRT1_2))
    const worst = Math.max(wavelength,angle,interior)
    const weak = {}
    for (const key of ['r','t']) weak[key] = matrix((i,j) =>
      tracked.some(o => Math.hypot(...o[key][i][j])<=phase_floor))
    return {wavelength,angle,interior,weak,status:worst<=tolerance ? 'sampled' : 'unresolved'}
  }))
  const depth = layers.reduce((s,l) => s+l.thickness_nm,0)
  check(Number.isFinite(depth),'Invalid stack depth')
  return {schema,kind:'calculated',source,device,basis,normalization:units,time_convention:time,
    incident_n:n,substrate_n:ns,reference_planes_nm:[0,depth],
    wavelengths_nm:W,angles_deg:A,tolerance,phase_floor,nodes,cells,evaluations:cache.size}
}
