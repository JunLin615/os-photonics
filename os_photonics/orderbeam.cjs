'use strict'

const te = require('./grating.cjs')
const tm = require('./tm.cjs')
const scale = ([a,b],s) => [s*a,s*b]
const norm = ([a,b]) => a*a+b*b
const dot = (a,b) => a.reduce((s,x,i) => s+x*b[i],0)

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// U+iV = 2 <conj(E_p) E_s>. The Jones coefficients include the
// square root of the positive outgoing / incident normal flux ratio.
function transform([I,Q,U,V],p,s) {
  const P = norm(p)*(I+Q)/2, S = norm(s)*(I-Q)/2
  const re = p[0]*s[0]+p[1]*s[1], im = p[0]*s[1]-p[1]*s[0]
  return [P+S,P-S,re*U-im*V,im*U+re*V]
}

module.exports = function orderbeam({
  stokes=[1,0,0,0],cone,incident_n=1,substrate_n=1,...profile
}) {
  check(Array.isArray(stokes) && stokes.length===4 && stokes.every(Number.isFinite) &&
    stokes[0]===1 && Math.hypot(...stokes.slice(1))<=1+1e-14,
    'Require physical unit-power Stokes [1,Q,U,V] in the p,s basis')
  check(cone && Array.isArray(cone.axis) && cone.axis.length===3 &&
    cone.axis.every(Number.isFinite) && Math.abs(Math.hypot(...cone.axis)-1)<1e-12 &&
    cone.axis[2]!==0,'Require a unit cone axis on one exterior side')
  const reflected = cone.axis[2]<0
  const side = reflected ? 'R' : 'T'
  const medium = reflected ? incident_n : substrate_n
  check(Number.isFinite(cone.na) && cone.na>=0 && cone.na<=medium,
    'Require 0 <= cone.na <= collection medium index')
  const axis = cone.axis.map(x => x/Math.hypot(...cone.axis))
  const half_angle_rad = Math.asin(cone.na/medium)
  const input = {...profile,incident_n,substrate_n,fields:false}
  const s = te(input), p = tm(input)
  const center = s.orders[s.harmonics]
  const q0 = center.q_front[0]
  // Beyond the retained range |kx| grows monotonically on each side
  // once all propagating channels have been included.
  const step = input.wavelength_nm/input.period_nm
  check((s.harmonics+1)*step-Math.abs(center.kx_over_k0)>Math.max(incident_n,substrate_n),
    'Increase harmonics to include every propagating order and resolve cutoffs')
  const orders = []
  const totals = {R:0,T:0}
  const local_sum = [0,0,0,0]
  const accepted = []
  for (const [i,a] of s.orders.entries()) {
    const b = p.orders[i]
    for (const channel of ['R','T']) {
      const front = channel==='R'
      const n = front ? incident_n : substrate_n
      const [q,decay] = front ? a.q_front : a.q_back
      check(q>0 || decay>0,'Exact grazing orders unsupported')
      if (q<=0) continue
      const direction = [a.kx_over_k0/n,0,(front ? -q : q)/n]
      const p_axis = [direction[2],0,-direction[0]]
      // p = y cross k. H_y = n E_p/Z0 on BOTH sides.
      const flux = Math.sqrt(q/q0)
      const jones = {
        p:scale(front ? b.r_H : b.t_H,incident_n/n*flux),
        s:scale(front ? a.r : a.t,flux)
      }
      const out = transform(stokes,jones.p,jones.s)
      const power = out[0]
      totals[channel] += power
      // atan2 preserves angular resolution near a zero aperture.
      const separation = Math.atan2(Math.hypot(axis[1],
        axis[2]*direction[0]-axis[0]*direction[2]),dot(axis,direction))
      const collected = channel===side && separation<=half_angle_rad+8*Number.EPSILON
      if (collected) {
        accepted.push(a.m)
        out.forEach((v,j) => { local_sum[j] += v })
      }
      orders.push({m:a.m,side:channel,direction,p_axis,s_axis:[0,1,0],jones,
        stokes:out,power,collected,separation_rad:separation})
    }
  }
  const {R,T} = totals
  const A = ((1+stokes[1])*p.A+(1-stokes[1])*s.A)/2
  check(Number.isFinite(R+T+A),'Nonfinite flux')
  return {stokes,R,T,A,balance_error:1-R-T-A,harmonics:s.harmonics,slices:s.slices,orders,
    collection:{side,axis,na:cone.na,half_angle_rad,accepted,power:local_sum[0],local_sum}}
}
