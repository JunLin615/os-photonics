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

// Gauss-Legendre nodes in normalized radial distance.
// Jacobian. Newton iteration uses Legendre polynomials by recurrence.
function quadrature(n) {
  return Array.from({length:n},(_,i) => {
    let x = Math.cos(pi*(i+0.75)/(n+0.5))
    for (let j=0; j<30; j++) {
      let P = 1, prev = 0
      for (let l=1; l<=n; l++) {
        const next = ((2*l-1)*x*P-(l-1)*prev)/l
        prev = P
        P = next
      }
      const derivative = n*(prev-x*P)/(1-x*x)
      if (Math.abs(P/derivative)<2e-15) {
        return {mu:x,weight:2/((1-x*x)*derivative**2)}
      }
      x -= P/derivative
    }
    throw new RangeError('Angular quadrature did not converge')
  })
}

function fields({points_nm=[],radial_nodes,orders,interior,k,x,eps,radius_nm,
  background_n,polarization,angle_deg,absorption_nm}) {
  check(Array.isArray(points_nm) && points_nm.length<=4096,'Expected up to 4096 x,z samples')
  const alpha = angle_deg*pi/180
  const Z = 376.730313668/background_n
  const te = polarization==='TE'
  const incident_irradiance_W_m2 = te ? 1/(2*Z) : Z/2
  const iTimes = ([a,b]) => [-b,a]
  const phases = [[1,0],[0,1],[-1,0],[0,-1]]
  const zero = [0,0]

  // u = k r. Each mode holds the scalar, radial derivative with respect
  // to u, and m times the scalar divided by u. Handle m=1 at the origin.
  function radial(rho,inside) {
    const u = x*rho
    const y = inside ? null : irregular(u,orders.length-1)
    let f = 1
    return orders.map(({m,a}) => {
      let scalar, dr, tangential
      if (inside) {
        const {j,d} = regular(m,scale(eps,u*u))
        const b = interior[m]
        const r = m ? rho**(m-1)/x : 0
        scalar = scale(mul(b,j),rho**m)
        dr = scale(mul(b,d),m ? r : u ? 1/u : 0)
        tangential = scale(mul(b,j),m*r)
      } else {
        // Only the scattered wave here. Add the exact incident wave below.
        const {j,d} = regular(m,[u*u,0])
        scalar = mul(a,[f*j[0],y[m]])
        dr = scale(mul(a,[f*d[0],m*y[m]-u*y[m+1]]),1/u)
        tangential = scale(scalar,m/u)
        f *= u/(2*(m+1))
      }
      const phase = scale(phases[m%4],m ? 2 : 1)
      return [scalar,dr,tangential].map(z => mul(phase,z))
    })
  }

  function evaluate(modes,rho,theta,inside) {
    const sx = Math.sin(theta), sz = Math.cos(theta)
    let field = zero, dr = zero, dt = zero
    for (let m=0; m<modes.length; m++) {
      const [v,r,t] = modes[m]
      const phi = m*(theta-alpha)
      field = add(field,scale(v,Math.cos(phi)))
      dr = add(dr,scale(r,Math.cos(phi)))
      dt = sub(dt,scale(t,Math.sin(phi)))
    }
    let dx = add(scale(dr,sx),scale(dt,sz))
    let dz = sub(scale(dr,sz),scale(dt,sx))
    if (!inside) {
      const phase = x*rho*Math.cos(theta-alpha)
      const inc = [Math.cos(phase),Math.sin(phase)]
      field = add(field,inc)
      dx = add(dx,scale(iTimes(inc),Math.sin(alpha)))
      dz = add(dz,scale(iTimes(inc),Math.cos(alpha)))
    }
    const e = inside ? eps : [1,0]
    // E and H below are normalized by the incident E and H magnitudes.
    const E = te ? [zero,field,zero] : [div(scale(iTimes(dz),-1),e),zero,div(iTimes(dx),e)]
    const H = te ? [iTimes(dz),zero,scale(iTimes(dx),-1)] : [zero,field,zero]
    const loss_per_nm = k*e[1]*(abs2(E[0])+abs2(E[1])+abs2(E[2]))
    const E_V_m = E.map(z => scale(z,te ? 1 : Z))
    const H_A_m = H.map(z => scale(z,te ? 1/Z : 1))
    const loss_W_m3 = loss_per_nm*1e9*incident_irradiance_W_m2
    check([loss_per_nm,loss_W_m3,...E_V_m.flat(),...H_A_m.flat()].every(Number.isFinite),
      'Nonfinite cylindrical fields')
    return {E_V_m,H_A_m,loss_per_nm,loss_W_m3}
  }

  const points = points_nm.map(point => {
    check(Array.isArray(point) && point.length===2 && point.every(Number.isFinite),
      'Expected [x_nm,z_nm] coordinates')
    const [px,pz] = point
    let rho = Math.hypot(px,pz)/radius_nm
    const theta = Math.atan2(px,pz)
    const boundary = Math.abs(rho-1)<=1e-13
    if (boundary) rho = 1
    check(rho<=1 || x*rho<=8,'Exterior points require k r <= 8')
    const region = boundary ? 'boundary' : rho<1 ? 'interior' : 'exterior'
    const out = {position_nm:point,region,...evaluate(radial(rho,rho<=1),rho,theta,rho<=1)}
    if (boundary) out.exterior_limit = evaluate(radial(1,false),1,theta,false)
    return out
  })
  const response = {points,incident_irradiance_W_m2}
  if (radial_nodes!==undefined) {
    check(Number.isInteger(radial_nodes) && radial_nodes>=2 && radial_nodes<=64,
      'Expected 2 to 64 radial_nodes')
    // Periodic angular rule integrates the squared truncated modes exactly.
    const count = 2*orders.length+1
    let integral = 0
    for (const {mu,weight} of quadrature(radial_nodes)) {
      const rho = (1+mu)/2
      const modes = radial(rho,true)
      let sum = 0
      for (let j=0; j<count; j++) sum += evaluate(modes,rho,2*pi*j/count,true).loss_per_nm
      integral += pi*radius_nm**2*weight*rho*sum/count
    }
    check(Number.isFinite(integral),'Nonfinite absorption integral')
    Object.assign(response,{radial_nodes,angular_nodes:count,area_absorption_nm:integral,
      area_error_nm:integral-absorption_nm})
  }
  return response
}

function solveModes({k,x,eps,max_order,polarization}) {
  const y = irregular(x,max_order)
  const orders = [], interior = []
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
    const a = eps[0]===1 && eps[1]===0 ? [0,0] : div(sub(scale(L,J),scale(j,D)),den)
    const b = div([0,W],den)
    interior.push(b)
    const weight = m===0 ? 1 : 2
    const scattering = 4*weight*abs2(a)/k
    // Inward flux of the internal solution, independent of optical subtraction.
    const absorption = -2*pi*weight*abs2(b)*(j[0]*L[1]-j[1]*L[0])/k
    scattering_nm += scattering
    absorption_nm += absorption
    orders.push({m,a,scattering_nm:scattering,absorption_nm:absorption})
    factor *= x/(2*(m+1))
  }
  return {orders,interior,scattering_nm,absorption_nm,wronskian_error}
}

function amplitude(orders,phi) {
  let sum = [0,0]
  for (const {m,a} of orders) sum = add(sum,scale(a,m ? 2*Math.cos(m*phi) : 1))
  return [4*sum[1],-4*sum[0]]
}

// In local right-handed p,s bases U+iV = 2 <conj(Ep) Es>.
// Each product contributes pp, ss, Re(conj(p)s), Im(conj(p)s).
function products(p,s,q=p,t=s) {
  return [p[0]*q[0]+p[1]*q[1],s[0]*t[0]+s[1]*t[1],
    p[0]*t[0]+p[1]*t[1],p[0]*t[1]-p[1]*t[0]]
}

function mueller([P,S,U,V],factor) {
  const a = (P+S)/2, b = (P-S)/2
  return [[a,b,0,0],[b,a,0,0],[0,0,U,-V],[0,0,V,U]].map(row => row.map(x => x*factor))
}

function collect({axis_deg,half_angle_deg,stokes=[1,0,0,0],nodes=32,
  rtol=1e-7,atol_nm=1e-12},source,other,k) {
  check(Number.isFinite(axis_deg) && Math.abs(axis_deg)<=360 &&
    Number.isFinite(half_angle_deg) && half_angle_deg>=0 && half_angle_deg<=180,
    'Expected an axis within ±360 degrees and a half angle from 0 to 180 degrees')
  check(Array.isArray(stokes) && stokes.length===4 && stokes.every(Number.isFinite) &&
    stokes[0]===1 && Math.hypot(...stokes.slice(1))<=1+1e-14,'Require physical [1,Q,U,V]')
  check(Number.isInteger(nodes) && nodes>=2 && nodes<=128 &&
    [rtol,atol_nm].every(v => Number.isFinite(v) && v>=0),'Invalid collection quadrature or limits')
  const [p,s] = source.polarization==='TM' ? [source,other] : [other,source]
  const scaleToWidth = 1/(8*pi*k)
  const center = (axis_deg-source.angle_deg)*pi/180, h = half_angle_deg*pi/180
  function response(phi) {
    const P = amplitude(p.orders,phi), S = amplitude(s.orders,phi)
    return {jones:[[P,[0,0]],[[0,0],S]],mueller_nm_per_rad:mueller(products(P,S),scaleToWidth)}
  }
  for (const ray of [source.forward,...source.far_field]) {
    Object.assign(ray,response((ray.angle_deg-source.angle_deg)*pi/180))
  }
  // Exact integration for the retained harmonic expansion. Using the
  // product-to-sum identity avoids clipping angular bins at sector edges.
  const integral = m => m===0 ? 2*h : 2*Math.cos(m*center)*Math.sin(m*h)/m
  const terms = p.orders.map(({m,a}) => [a,s.orders[m].a].map(([r,i]) =>
    scale([i,-r],m ? 8 : 4)))
  const exact = [0,0,0,0], sampled = [0,0,0,0]
  for (let i=0; i<terms.length; i++) for (let j=0; j<terms.length; j++) {
    const weight = (integral(i-j)+integral(i+j))/2
    products(...terms[i],...terms[j]).forEach((v,l) => { exact[l] += v*weight })
  }
  for (const {mu,weight} of quadrature(nodes)) {
    const phi = center+h*mu
    const data = products(amplitude(p.orders,phi),amplitude(s.orders,phi))
    data.forEach((v,l) => { sampled[l] += h*weight*v })
  }
  const mueller_nm = mueller(exact,scaleToWidth)
  const sampled_nm = mueller(sampled,scaleToWidth)
  const sampledValues = sampled_nm.flat()
  const diff = mueller_nm.flat().map((x,i) => Math.abs(x-sampledValues[i]))
  const max_error_nm = Math.max(...diff)
  const limit_nm = atol_nm+rtol*Math.abs(mueller_nm[0][0])
  const stokes_nm = mueller_nm.map(row => row.reduce((v,x,i) => v+x*stokes[i],0))
  const width_nm = stokes_nm[0]
  const total_nm = ((1+stokes[1])*p.scattering_nm+(1-stokes[1])*s.scattering_nm)/2
  check([max_error_nm,limit_nm,total_nm,...stokes_nm].every(Number.isFinite),
    'Nonfinite integrated Mueller matrix')
  return {axis_deg,half_angle_deg,stokes,mueller_nm,stokes_nm,width_nm,total_nm,
    fraction:total_nm===0 ? null : width_nm/total_nm,
    quadrature:{nodes,sampled_nm,max_error_nm,limit_nm,passed:max_error_nm<=limit_nm}}
}

module.exports = function cylinder({
  wavelength_nm,radius_nm,n,background_n=1,polarization='TE',
  angle_deg=0,directions=128,max_order,points_nm,radial_nodes,collection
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

  const config = {k,x,eps,max_order,polarization}
  const {orders,interior,scattering_nm,absorption_nm,wronskian_error} = solveModes(config)
  function far(degrees) {
    const phi = (degrees-angle_deg)*pi/180
    const F = amplitude(orders,phi)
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
  const response = {polarization,angle_deg,size_parameter:x,internal_size:internal,
    max_order,estimated_order:estimate,orders,forward,far_field,
    extinction_nm,scattering_nm,absorption_nm,balance_error_nm,
    integrated_nm,angular_error_nm,wronskian_error,warnings}
  if (collection!==undefined) {
    check(collection && typeof collection==='object','Invalid collection request')
    const other = solveModes({...config,polarization:polarization==='TE' ? 'TM' : 'TE'})
    response.collection = collect(collection,response,other,k)
    if (!response.collection.quadrature.passed) warnings.push('sector_quadrature_error')
  }
  if (points_nm!==undefined || radial_nodes!==undefined) {
    Object.assign(response,fields({points_nm,radial_nodes,orders,interior,k,x,eps,radius_nm,
      background_n,polarization,angle_deg,absorption_nm}))
  }
  return response
}
