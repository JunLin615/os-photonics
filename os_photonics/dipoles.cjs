'use strict'

// Vector electric dipole approximation for 3D sphere clusters. Complex pairs are [re,im].
const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const abs2 = ([a,b]) => a*a+b*b
const phasor = t => [Math.cos(t), Math.sin(t)]
const array = (n,fn) => Array.from({length:n}, (_,i) => fn(i))
const pi = Math.PI

function check(test, message) {
  if (!test) throw new RangeError(message)
}

function epsilon(n) {
  if (Number.isFinite(n)) n = [n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) &&
    n[0]>0 && n[1]>=0, 'Index must be passive n or [n,k] with n>0 and k>=0')
  return mul(n,n)
}

// Gaussian elimination with partial pivoting on [I - G alpha | E_inc].
function solve(rows) {
  const n = rows.length
  for (let i=0; i<n; i++) {
    let p = i
    for (let j=i+1; j<n; j++) {
      if (abs2(rows[j][i]) > abs2(rows[p][i])) p = j
    }
    const tmp = rows[p]
    rows[p] = rows[i]
    rows[i] = tmp
    const pivot = rows[i][i]
    check(abs2(pivot)>1e-26, 'Unresolved near-singular dipole system')
    const inverse = scale([pivot[0],-pivot[1]], 1/abs2(pivot))
    for (let k=i+1; k<=n; k++) rows[i][k] = mul(rows[i][k],inverse)
    for (let j=i+1; j<n; j++) {
      const factor = rows[j][i]
      for (let k=i+1; k<=n; k++) rows[j][k] = sub(rows[j][k],mul(factor,rows[i][k]))
    }
  }
  const field = []
  for (let i=n-1; i>=0; i--) {
    let val = rows[i][n]
    for (let j=i+1; j<n; j++) val = sub(val,mul(rows[i][j],field[j]))
    field[i] = val
  }
  return field
}

const vector = v => Array.isArray(v) && v.length===3 && v.every(Number.isFinite)
const dot = (a,b) => a.reduce((sum,x,i) => sum+x*b[i],0)
const projection = (u,v) => u.reduce((sum,x,i) => add(sum,scale(v[i],x)),[0,0])
const norm2 = v => v.reduce((sum,x) => sum+abs2(x),0)
const conj = ([x,y]) => [x,-y]

function incident(direction,polarization) {
  check(vector(direction) && Math.abs(Math.hypot(...direction)-1)<1e-12,
    'Expected a real unit propagation direction')
  check(Array.isArray(polarization) && polarization.length===3, 'Expected electric xyz vector')
  const E = polarization.map(v => {
    if (Number.isFinite(v)) return [v,0]
    check(Array.isArray(v) && v.length===2 && v.every(Number.isFinite),'Invalid complex field')
    return v
  })
  const norm = Math.sqrt(norm2(E))
  check(Number.isFinite(norm) && norm>0, 'Expected nonzero polarization')
  const unit = E.map(x => scale(x,1/norm))
  check(abs2(projection(direction,unit))<1e-24, 'Polarization must be transverse')
  return unit
}

// Gauss-Legendre nodes in mu = cos(theta), including the solid angle
// Jacobian. Newton iteration uses Legendre polynomials by recurrence.
function quadrature(n) {
  return array(n,i => {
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

module.exports = function dipoles({
  wavelength_nm, spheres, direction=[0,0,1], polarization=[1,0,0],
  background_n=1, polar_nodes=12, azimuth_nodes=24, fields=false
}) {
  check([wavelength_nm,background_n].every(x => Number.isFinite(x) && x>0),
    'Expected positive vacuum wavelength and real background index')
  check(Array.isArray(spheres) && spheres.length>=1 && spheres.length<=64,
    'Expected 1 to 64 spheres')
  check(Number.isInteger(polar_nodes) && polar_nodes>=2 && polar_nodes<=96 &&
    Number.isInteger(azimuth_nodes) && azimuth_nodes>=3 && azimuth_nodes<=192,
    'Expected 2 to 96 polar and 3 to 192 azimuthal nodes')
  check(typeof fields==='boolean','Expected boolean fields')
  const unit = incident(direction,polarization)
  const k = 2*pi*background_n/wavelength_nm
  const particles = spheres.map(({center_nm:r,radius_nm:a,n}) => {
    check(vector(r) && Number.isFinite(a) && a>0, 'Invalid sphere geometry')
    const eps = scale(epsilon(n),1/background_n**2)
    const contrast = sub(eps,[1,0])
    // Dressed polarizability in volume units with outgoing radiation reaction.
    const denominator = sub(add(eps,[2,0]),mul([0,2*(k*a)**3/3],contrast))
    const factor = a**3/abs2(denominator)
    const alpha = scale(mul(contrast,conj(denominator)),factor)
    const loss = 3*eps[1]*factor
    const E = unit.map(v => mul(v,phasor(k*dot(direction,r))))
    return {r,a,alpha,loss,E,internal_ka:k*a*Math.sqrt(Math.hypot(...eps))}
  })

  let max_separation_nm = 0, max_fill_ratio = 0
  const size = 3*particles.length
  const rows = array(size,i => array(size,j => [i===j ? 1 : 0,0]))
  particles.forEach((target,i) => {
    target.E.forEach((v,l) => rows[3*i+l].push(v))
    particles.forEach((source,j) => {
      if (i===j) return
      const dr = target.r.map((x,l) => x-source.r[l])
      const r = Math.hypot(...dr)
      check(Number.isFinite(r) && r>target.a+source.a,'Spheres must be separated')
      max_separation_nm = Math.max(max_separation_nm,r)
      max_fill_ratio = Math.max(max_fill_ratio,(target.a+source.a)/r)
      const u = dr.map(x => x/r)
      const t = k*r
      const prefactor = scale(mul(phasor(t),source.alpha),-1/r**3)
      for (let l=0; l<3; l++) {
        for (let m=0; m<3; m++) {
          const I = l===m ? 1 : 0, uu = u[l]*u[m]
          const near = 3*uu-I
          rows[3*i+l][3*j+m] = mul(prefactor,[t*t*(I-uu)+near,-t*near])
        }
      }
    })
  })
  const solution = solve(rows)
  let extinction_nm2 = 0, absorption_nm2 = 0
  const moments = particles.map(({alpha,E,loss},i) => {
    const exciting = solution.slice(3*i,3*i+3)
    const moment_nm3 = exciting.map(v => mul(alpha,v))
    const absorbed = 4*pi*k*loss*norm2(exciting)
    absorption_nm2 += absorbed
    E.forEach((e,l) => {
      extinction_nm2 += 4*pi*k*mul(conj(e),moment_nm3[l])[1]
    })
    return {exciting,moment_nm3,absorption_nm2:absorbed}
  })

  const far_field = []
  let scattering_nm2 = 0
  for (const {mu,weight} of quadrature(polar_nodes)) {
    const s = Math.sqrt(1-mu*mu)
    for (let j=0; j<azimuth_nodes; j++) {
      const phi = 2*pi*j/azimuth_nodes
      const u = [s*Math.cos(phi),s*Math.sin(phi),mu]
      const sum = array(3,() => [0,0])
      moments.forEach(({moment_nm3},i) => {
        const phase = phasor(-k*dot(u,particles[i].r))
        moment_nm3.forEach((v,l) => { sum[l] = add(sum[l],mul(phase,v)) })
      })
      const along = projection(u,sum)
      const F_nm = sum.map((v,l) => scale(sub(v,scale(along,u[l])),k*k))
      const differential_nm2_sr = norm2(F_nm)
      const weight_sr = weight*2*pi/azimuth_nodes
      scattering_nm2 += differential_nm2_sr*weight_sr
      if (fields) far_field.push({direction:u,F_nm,differential_nm2_sr,weight_sr})
    }
  }
  const balance_error_nm2 = extinction_nm2-scattering_nm2-absorption_nm2
  const diagnostics = {max_ka:Math.max(...particles.map(p => k*p.a)),
    max_internal_ka:Math.max(...particles.map(p => p.internal_ka)),
    max_fill_ratio, phase_span:k*max_separation_nm}
  check([balance_error_nm2,...Object.values(diagnostics)].every(Number.isFinite),
    'Nonfinite result, check length and index scales')
  const result = {method:'radiation-corrected coupled electric dipoles',diagnostics,
    polar_nodes,azimuth_nodes,moments,extinction_nm2,absorption_nm2,
    scattering_nm2,balance_error_nm2}
  if (fields) result.far_field = far_field
  return result
}
