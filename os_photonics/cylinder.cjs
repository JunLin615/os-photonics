'use strict'

const pi = Math.PI
const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const abs2 = ([a,b]) => a*a+b*b
const div = (z,[a,b]) => scale(mul(z,[a,-b]),1/(a*a+b*b))

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// J_m(z), z J'_m(z), both divided by (z/2)^m/m!. This avoids
// evaluating tiny complex powers and remains finite at zeros of J_m.
function regular(m,z2) {
  let term = [1,0], j = [1,0], d = [m,0]
  for (let l=1; l<=48; l++) {
    term = scale(mul(term,z2),-1/(4*l*(m+l)))
    j = add(j,term)
    d = add(d,scale(term,m+2*l))
  }
  return {j,d}
}

// Logarithmic Frobenius series for Y0 and Y1 = -Y0', then stable
// upward recurrence of the irregular exterior solution.
function irregular(x,order) {
  const log = Math.log(x/2)+0.5772156649015329
  let term = 1, harmonic = 0, value = 0, derivative = 0
  for (let l=0; l<48; l++) {
    value += term*(log-harmonic)
    derivative += term*(1+2*l*(log-harmonic))
    term *= -x*x/(4*(l+1)**2)
    harmonic += 1/(l+1)
  }
  const y = [2*value/pi,-2*derivative/(pi*x)]
  for (let m=1; m<=order; m++) y.push(2*m*y[m]/x-y[m-1])
  return y
}

module.exports = function cylinder({
  wavelength_nm,radius_nm,n,background_n=1,polarization='TE',
  angle_deg=0,directions=128,max_order
}) {
  check([wavelength_nm,radius_nm,background_n].every(v => Number.isFinite(v) && v>0),
    'Require positive lengths and a real positive host index')
  if (Number.isFinite(n)) n = [n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) && n[0]>0 && n[1]>=0,
    'Require passive n or [n,kappa]')
  check(polarization==='TE' || polarization==='TM','Expected TE (Ey) or TM (Hy)')
  check(Number.isFinite(angle_deg) && Math.abs(angle_deg)<=360,'Require |angle_deg| <= 360')
  check(Number.isInteger(directions) && directions>=4 && directions<=4096,
    'Require 4 to 4096 angular samples')
  const k = 2*pi*background_n/wavelength_nm, x = k*radius_nm
  const ratio = scale(n,1/background_n)
  const eps = mul(ratio,ratio), internal = x*Math.hypot(...ratio)
  check(x>=0.001 && x<=8 && internal>=1e-5 && internal<=10,
    'Require 0.001 <= ka <= 8 and 1e-5 <= |k_inside|a <= 10')
  const size = Math.max(x,internal)
  const estimate = Math.ceil(size+4*Math.cbrt(size)+5)
  if (max_order===undefined) max_order = estimate
  check(Number.isInteger(max_order) && max_order>=0 && max_order<=28,
    'Require 0 to 28 maximum order')

  const y = irregular(x,max_order)
  const orders = []
  let factor = 1, scattering_nm = 0, absorption_nm = 0, wronskian_error = 0
  for (let m=0; m<=max_order; m++) {
    const host = regular(m,[x*x,0])
    const J = factor*host.j[0], D = factor*host.d[0]
    const H = [J,y[m]], G = [D,m*y[m]-x*y[m+1]]
    const W = J*G[1]-D*y[m]
    wronskian_error = Math.max(wronskian_error,Math.abs(W-2/pi))
    const {j,d} = regular(m,scale(eps,x*x))
    const L = polarization==='TE' ? d : div(d,eps)
    // Match J + a H = b j and D + a G = b L at the material boundary.
    const den = sub(mul(j,G),mul(L,H))
    const a = div(sub(scale(L,J),scale(j,D)),den)
    const b = div([0,W],den)
    const weight = m===0 ? 1 : 2
    const scattering = 4*weight*abs2(a)/k
    // Inward flux of the internal solution, independent of optical subtraction.
    const absorption = -2*pi*weight*abs2(b)*(j[0]*L[1]-j[1]*L[0])/k
    scattering_nm += scattering
    absorption_nm += absorption
    orders.push({m,a,scattering_nm:scattering,absorption_nm:absorption})
    factor *= x/(2*(m+1))
  }
  function far(degrees) {
    const phi = (degrees-angle_deg)*pi/180
    let sum = [0,0]
    for (const {m,a} of orders) sum = add(sum,scale(a,m ? 2*Math.cos(m*phi) : 1))
    const F = [4*sum[1],-4*sum[0]]
    return {angle_deg:degrees,F,differential_nm_per_rad:abs2(F)/(8*pi*k)}
  }
  const far_field = Array.from({length:directions},(_,j) => far(j*360/directions))
  const integrated_nm = far_field.reduce((s,o) => s+o.differential_nm_per_rad,0)*2*pi/directions
  const forward = far(angle_deg)
  const extinction_nm = forward.F[1]/k
  const balance_error_nm = extinction_nm-scattering_nm-absorption_nm
  const angular_error_nm = integrated_nm-scattering_nm
  check([balance_error_nm,angular_error_nm,wronskian_error].every(Number.isFinite) &&
    wronskian_error<1e-9,'Unresolved cylindrical wave expansion')
  const warnings = []
  if (max_order<estimate) warnings.push('check_order_truncation')
  if (directions<=2*max_order) warnings.push('angular_aliasing_possible')
  return {polarization,angle_deg,size_parameter:x,internal_size:internal,
    max_order,estimated_order:estimate,orders,forward,far_field,
    extinction_nm,scattering_nm,absorption_nm,balance_error_nm,
    integrated_nm,angular_error_nm,wronskian_error,warnings}
}
