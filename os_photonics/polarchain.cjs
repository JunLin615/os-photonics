'use strict'

const film = require('./film.cjs')
const anisotropic = require('./anisotropic.cjs')
const oblique = require('./oblique.cjs')
const vectororders = require('./vectororders.cjs')
const orderbeam = require('./orderbeam.cjs')

const xyz = [[1,0,0],[0,1,0],[0,0,1]]
const zero = [0,0]
const identity = [[[1,0],zero],[zero,[1,0]]]
const positive = x => Number.isFinite(x) && x>0
const dot = (a,b) => a.reduce((v,x,i) => v+x*b[i],0)
const plus = ([a,b],[c,d]) => [a+c,b+d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const product = (A,B) => A.map(r => [0,1].map(j =>
  plus(mul(r[0],B[0][j]),mul(r[1],B[1][j]))))
const diag = (a,b) => [[a,zero],[zero,b]]
const sign = convention => convention==='p_conj_s' ? 1 : -1

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function triad(basis,rightHanded) {
  check(Array.isArray(basis) && basis.length===3 && basis.every(v =>
    Array.isArray(v) && v.length===3 && v.every(Number.isFinite) &&
    Math.abs(Math.hypot(...v)-1)<1e-10),'Require three unit axes')
  const [x,y,z] = basis
  check([dot(x,y),dot(x,z),dot(y,z)].every(v => Math.abs(v)<1e-10),'Axes must be orthogonal')
  const cross = x.map((_,i) => x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3])
  const hand = dot(cross,z)>0 ? 1 : -1
  check(!rightHanded || hand===1,'Device frame must be right handed')
  return hand
}

function port({wavelength_nm,index,direction,p_axis,s_axis,v_convention,unit,handedness:expected,
  time_convention='exp(-iwt)',normalization='power waves in sqrt(W)'}) {
  check(time_convention==='exp(-iwt)' && normalization==='power waves in sqrt(W)',
    'Unsupported time convention or amplitude normalization')
  check(positive(wavelength_nm) && positive(index) && unit==='W','Expected nm, positive index and W')
  check(['conj_p_s','p_conj_s'].includes(v_convention),'Specify Stokes V convention')
  const handedness = triad([p_axis,s_axis,direction],false)
  check(expected===undefined || expected===handedness,'Basis handedness mismatch')
  return {wavelength_nm,index,direction,p_axis,s_axis,v_convention,unit,handedness,
    time_convention,normalization}
}

// C_ij = <E_i conj(E_j)> in power-wave amplitudes. Only the Stokes
// encoding changes with V convention. Physical basis flips act through J.
function propagate(source,J,target) {
  const [I,Q,U,V] = source.stokes_W
  const d = sign(source.v_convention)*V/2
  const C = [[[(I+Q)/2,0],[U/2,d]],[[U/2,-d],[(I-Q)/2,0]]]
  const adjoint = [0,1].map(i => J.map(r => [r[i][0],-r[i][1]]))
  const [[x,[re,im]],[,y]] = product(product(J,C),adjoint)
  const stokes_W = [x[0]+y[0],x[0]-y[0],2*re,2*sign(target.v_convention)*im]
  check(stokes_W.every(Number.isFinite),'Unresolved Stokes propagation')
  return {...target,stokes_W}
}

function connection(from,to,distance_nm) {
  check(from.wavelength_nm===to.wavelength_nm && from.index===to.index,
    'Wavelength or medium mismatch')
  check(Math.hypot(...from.direction.map((x,i) => x-to.direction[i]))<1e-10,
    'Propagation direction mismatch')
  check(Number.isFinite(distance_nm) && distance_nm>=0,'Expected nonnegative distance_nm')
  const turns = distance_nm*from.index/from.wavelength_nm
  check(turns<1e7,'Unresolved propagation phase')
  const phase = 2*Math.PI*(turns%1)
  return [to.p_axis,to.s_axis].map(v => [from.p_axis,from.s_axis].map(w =>
    scale([Math.cos(phase),Math.sin(phase)],dot(v,w))))
}

function stage({device,side,frame_axes=xyz,m,n}) {
  check(device && ['R','T'].includes(side),'Require a device and R or T side')
  triad(frame_axes,true)
  const world = v => xyz.map((_,j) => dot(v,frame_axes.map(r => r[j])))
  const {task,wavelength_nm,angle_deg:theta=0,azimuth_deg:az=0,incident_n:n0=1,
    substrate_n:ns=1} = device
  const load = task==='oblique' && side==='R' && ns!==null && typeof ns==='object'
  check(positive(n0) && (load||positive(ns)) && positive(wavelength_nm),'Require real positive propagating port indices')
  check(device.polarization===undefined && device.stokes===undefined &&
    device.stokes_W===undefined && device.cone===undefined,'Specify only source polarization and one port')
  check(task==='vectororders' || az===0,'Rotate the device frame to set azimuth')
  const index = side==='R' ? n0 : ns
  const make = (index,direction,p_axis,s_axis) => port({index,wavelength_nm,
    unit:'W',v_convention:'conj_p_s',direction:world(direction),p_axis:world(p_axis),s_axis:world(s_axis)})
  const t = theta*Math.PI/180, ci = Math.cos(t), si = Math.sin(t)
  let entrance = make(n0,[si,0,ci],[ci,0,-si],xyz[1])
  if (task==='vectororders' || task==='orderbeam') {
    check(Number.isInteger(m) && Number.isInteger(n),'Specify both signed order indices m,n')
    const result = task==='vectororders' ? vectororders(device) :
      orderbeam({...device,cone:{axis:[0,0,1],na:0}})
    if (result.incident) {
      const a = result.incident
      entrance = make(n0,a.direction,a.p_axis,a.s_axis)
    }
    const selected = result.orders.find(o => o.side===side && o.m===m && (o.n??0)===n)
    check(selected,'No propagating order at requested port')
    const exit = make(index,selected.direction,selected.p_axis,selected.s_axis)
    const J = selected.jones
    return {entrance,exit,jones:task==='vectororders' ? J : diag(J.p,J.s),
      warnings:result.warnings??['refinement_required']}
  }
  check(m===undefined && n===undefined,'Order indices only apply to periodic devices')
  check(['film','anisotropic','oblique'].includes(task),'Unsupported device or non-power response')
  const tangential = side==='R' ? 'r' : 't'
  const request = {...device,incident_n:n0,substrate_n:ns}
  let raw
  if (task==='film') {
    const solve = polarization => film({...request,polarization})[tangential]
    raw = diag(solve('p'),solve('s'))
  } else {
    raw = (task==='anisotropic' ? anisotropic : oblique.direct)(request)[tangential]
  }
  const sx = n0*si/index
  check(1-sx*sx>1e-14,'Evanescent or grazing exit')
  const cz = (side==='R' ? -1 : 1)*Math.sqrt(1-sx*sx)
  const exit = make(index,[sx,0,cz],[cz,0,-sx],xyz[1])
  // Fixed tangential E to full p,s, including reflected p reversal.
  const flux = Math.sqrt(index*Math.abs(cz)/(n0*ci))
  const jones = raw.map((r,i) => r.map((v,j) => scale(v,flux*(j ? 1 : ci)/(i ? 1 : cz))))
  return {entrance,exit,jones,warnings:[]}
}

module.exports = function polarchain({source,stages=[],receiver}) {
  check(source && Array.isArray(stages) && stages.length<=16 && (stages.length || receiver),
    'Require a source and up to 16 stages or a receiver')
  check(!receiver || receiver.stokes_W===undefined,'Receiver specifies a basis, not a second source')
  const input = {...port(source),stokes_W:source.stokes_W}
  const s = input.stokes_W
  check(Array.isArray(s) && s.length===4 && s.every(Number.isFinite) &&
    s[0]>=0 && Math.hypot(...s.slice(1))<=s[0]*(1+1e-12),'Invalid Stokes watts')
  let output = input, jones = identity
  const path = stages.map(spec => {
    const device = stage(spec)
    const distance_nm = spec.distance_nm===undefined ? 0 : spec.distance_nm
    const link = connection(output,device.entrance,distance_nm)
    const incident = propagate(output,link,device.entrance)
    output = propagate(incident,device.jones,device.exit)
    jones = product(device.jones,product(link,jones))
    return {task:spec.device.task,side:spec.side,m:spec.m,n:spec.n,distance_nm,link,incident,
      jones:device.jones,output,warnings:device.warnings,
      unselected_W:incident.stokes_W[0]-output.stokes_W[0]}
  })
  let final_link = null
  if (receiver!==undefined) {
    const to = port(receiver)
    final_link = connection(output,to,0)
    output = propagate(output,final_link,to)
    jones = product(final_link,jones)
  }
  return {input,path,output,jones,final_link,time_convention:'exp(-iwt)',
    normalization:'power waves in sqrt(W)',model:'single pass, one selected ray per stage'}
}

module.exports.stage=stage
module.exports.propagate=propagate
