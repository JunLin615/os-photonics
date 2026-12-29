'use strict'

const dipoles = require('./dipoles.cjs')
const vector = v => Array.isArray(v) && v.length===3 && v.every(Number.isFinite)
const positive = v => Number.isFinite(v) && v>0
const equivalent = Math.cbrt(3/(4*Math.PI))

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// A cubic Clausius-Mossotti point has static volume polarizability
// 3 d^3 (eps-1)/(4 pi (eps+2)). Parameterize this same point in the
// dipole kernel as b^3 (eps'-1)/(eps'+2), with b smaller than half
// the nearest separation. Only that product enters radiation reaction,
// material absorption and interactions. b and eps' are numerical parameters.
function pointIndex([n,k],host,bOverPitch) {
  if (bOverPitch===equivalent) return [n,k]
  const rho = (equivalent/bOverPitch)**3
  const re = (n/host)**2-(k/host)**2
  const im = 2*(n/host)*(k/host)
  const a = re+2-rho*(re-1), b = (1-rho)*im
  const den = a*a+b*b
  const x = 1+3*rho*((re-1)*a+im*b)/den
  const y = 9*rho*im/den
  check(Number.isFinite(x) && Number.isFinite(y) && (x>0 || y>0),
    'Index contrast outside the passive point parameterization')
  const major = Math.sqrt((Math.hypot(x,y)+Math.abs(x))/2)
  const minor = y/(2*major)
  return x>=0 ? [host*major,host*minor] : [host*minor,host*major]
}

module.exports = function voxel({
  wavelength_nm, pitch_nm, cells, origin_nm=[0,0,0], background_n=1,
  direction,polarization,polar_nodes,azimuth_nodes,fields
}) {
  check([wavelength_nm,pitch_nm,background_n].every(positive), 'Expected positive lengths and host index')
  check(vector(origin_nm),'Expected origin_nm xyz')
  check(Array.isArray(cells) && cells.length>0 && cells.length<=64,'Expected 1 to 64 cubic cells')
  let max_index = 0
  const sites = cells.map(({ijk,n}) => {
    check(vector(ijk) && ijk.every(Number.isSafeInteger),'Expected integer ijk')
    if (Number.isFinite(n)) n = [n,0]
    check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) && n[0]>0 && n[1]>=0,
      'Expected passive cell index n or [n,k]')
    max_index = Math.max(max_index,Math.hypot(...n))
    return {ijk,n,center_nm:ijk.map((v,j) => origin_nm[j]+pitch_nm*v)}
  })
  const spheres = sites.map(({center_nm,n,ijk},i) => {
    let ratio = equivalent
    sites.forEach((other,j) => {
      if (i===j) return
      const distance = Math.hypot(...ijk.map((v,l) => v-other.ijk[l]))
      check(distance>0,'Duplicate voxel')
      ratio = Math.min(ratio,0.499*distance)
    })
    return {center_nm,radius_nm:pitch_nm*ratio,n:pointIndex(n,background_n,ratio)}
  })
  const result = dipoles({wavelength_nm,spheres,direction,polarization,background_n,
    polar_nodes,azimuth_nodes,fields})
  const k0 = 2*Math.PI/wavelength_nm
  result.method = 'cubic Clausius-Mossotti discrete dipoles with radiation reaction'
  result.diagnostics = {phase_span:result.diagnostics.phase_span,
    host_kd:k0*background_n*pitch_nm,max_internal_kd:k0*max_index*pitch_nm,
    volume_nm3:sites.length*pitch_nm**3}
  check(Object.values(result.diagnostics).every(Number.isFinite),'Nonfinite voxel scales')
  result.moments = result.moments.map((moment,i) => ({
    ijk:sites[i].ijk, center_nm:sites[i].center_nm, ...moment
  }))
  return result
}
