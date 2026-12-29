'use strict'

const voxel = require('./voxel.cjs')
const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const phase = t => [Math.cos(t),Math.sin(t)]
const minus = (a,b) => a.map((x,i) => x-b[i])
const dot = (a,b) => a.reduce((s,x,i) => s+x*b[i],0)
const projection = (u,v) => u.reduce((s,x,i) => add(s,scale(v[i],x)),[0,0])
const norm = v => Math.hypot(...v.flat())
const zero = () => [[0,0],[0,0],[0,0]]

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function cross(u,v) {
  return u.map((_,i) => {
    const j = (i+1)%3, l = (i+2)%3
    return sub(scale(v[l],u[j]),scale(v[j],u[l]))
  })
}

// H is impedance-scaled. The real part of E cross H* is normalized
// by the incident time-averaged plane-wave intensity.
function fields(E,H) {
  const flux = E.map((_,i) => {
    const j = (i+1)%3, l = (i+2)%3
    return dot(E[j],H[l])-dot(E[l],H[j])
  })
  check([norm(E),norm(H),...flux].every(Number.isFinite),'Nonfinite sampled field')
  return {E,H,flux}
}

function discrepancy(actual,estimate) {
  const absolute = norm(actual.map((x,i) => sub(x,estimate[i])))
  const magnitude = norm(actual)
  return {absolute,relative:magnitude===0 ? null : absolute/magnitude}
}

module.exports = function nearfield({device,points_nm}) {
  check(device && Array.isArray(device.cells),'Expected voxel device')
  check(Array.isArray(points_nm) && points_nm.length>0 && points_nm.every(p =>
    Array.isArray(p) && p.length===3 && p.every(Number.isFinite)), 'Expected xyz sample positions')
  const {direction=[0,0,1],polarization=[1,0,0],background_n=1,
    pitch_nm,wavelength_nm,origin_nm=[0,0,0]} = device
  const solution = voxel({...device,fields:false})
  const k = 2*Math.PI*background_n/wavelength_nm
  const vector = polarization.map(v => Number.isFinite(v) ? [v,0] : v)
  const magnitude = norm(vector)

  const samples = points_nm.map(point_nm => {
    const plane = scale(phase(k*dot(direction,point_nm)),1/magnitude)
    const wave = vector.map(v => mul(plane,v))
    const incident = fields(wave,cross(direction,wave))
    const E = zero(), H = zero(), F = zero()
    let clearance_nm = Infinity, nearest_nm = Infinity, max_phase_error_rad = 0
    const r0 = minus(point_nm,origin_nm)
    const R = Math.hypot(...r0)
    const view = R===0 ? null : r0.map(v => v/R)
    for (const {center_nm,moment_nm3:p} of solution.moments) {
      const dr = minus(point_nm,center_nm)
      const r = Math.hypot(...dr)
      const gap = Math.hypot(...dr.map(v => Math.max(0,Math.abs(v)-pitch_nm/2)))
      check(gap>0 && Number.isFinite(r),'Samples must lie strictly outside all occupied cubes')
      nearest_nm = Math.min(nearest_nm,r)
      clearance_nm = Math.min(clearance_nm,gap)
      const u = dr.map(x => x/r)
      const longitudinal = projection(u,p)
      const rotation = cross(u,p)
      const outgoing = scale(phase(k*r),1/r)
      const near = [1/(r*r),-k/r]
      const magnetic = mul(outgoing,[k*k,k/r])
      for (let i=0; i<3; i++) {
        const parallel = scale(longitudinal,u[i])
        const radiation = scale(sub(p[i],parallel),k*k)
        const induction = mul(near,sub(scale(parallel,3),p[i]))
        E[i] = add(E[i],mul(outgoing,add(radiation,induction)))
        H[i] = add(H[i],mul(magnetic,rotation[i]))
      }

      // Fraunhofer expansion about the grid origin, retaining each
      // dipole phase, dropping all inverse powers beyond 1/R.
      if (view) {
        const offset = dot(view,minus(center_nm,origin_nm))
        const factor = scale(phase(-k*offset),k*k)
        const axial = projection(view,p)
        max_phase_error_rad = Math.max(max_phase_error_rad,Math.abs(k*((r-R)+offset)))
        for (let i=0; i<3; i++) {
          F[i] = add(F[i],mul(factor,sub(p[i],scale(axial,view[i]))))
        }
      }
    }
    const scattered = fields(E,H)
    const total = fields(E.map((v,i) => add(v,incident.E[i])),H.map((v,i) => add(v,incident.H[i])))
    let far = null
    if (view) {
      const factor = scale(phase(k*R),1/R)
      const farE = F.map(v => mul(factor,v))
      const farH = cross(view,farE)
      far = {direction:view,radius_nm:R,F_nm:F,...fields(farE,farH),max_phase_error_rad,
        E_error:discrepancy(E,farE),H_error:discrepancy(H,farH)}
    }
    return {point_nm,clearance_nm,nearest_nm,nearest_kr:k*nearest_nm,
      clearance_over_pitch:clearance_nm/pitch_nm,incident,scattered,total,far}
  })
  return {method:'exterior electric dipole fields',diagnostics:solution.diagnostics,
    balance_error_nm2:solution.balance_error_nm2,samples}
}
