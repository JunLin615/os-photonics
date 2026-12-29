'use strict'

// Matrix-free cubic discrete dipoles. Complex pairs are [re,im].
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

function divide(a,b) {
  return scale(mul(a,conj(b)),1/abs2(b))
}

// Interleave six real numbers per site: Ex, Ey, Ez as complex pairs.
function inner(a,b) {
  let x = 0, y = 0
  for (let i=0; i<a.length; i+=2) {
    x += a[i]*b[i]+a[i+1]*b[i+1]
    y += a[i]*b[i+1]-a[i+1]*b[i]
  }
  return [x,y]
}

function axpy(y,[a,b],x) {
  for (let i=0; i<y.length; i+=2) {
    y[i] += a*x[i]-b*x[i+1]
    y[i+1] += b*x[i]+a*x[i+1]
  }
}

function rotate({c,s},a,b) {
  return [add(scale(a,c),mul(s,b)),sub(scale(b,c),mul(conj(s),a))]
}

// Restarted complex GMRES. Reorthogonalize once and use unitary rotations
// on the small Hessenberg system. Only a recomputed residual can pass.
function gmres(apply,b,rtol,max_iterations,restart) {
  const x = b.slice()
  const bnorm = Math.sqrt(inner(b,b)[0])
  let iterations = 0, matvecs = 0
  const history = []
  function result(status) {
    return {x,status,iterations,matvecs,residual:history.at(-1).residual,history}
  }
  while (true) {
    const r = b.slice()
    axpy(r,[-1,0],apply(x))
    matvecs++
    const beta = Math.sqrt(inner(r,r)[0])
    check(Number.isFinite(beta),'Nonfinite residual')
    history.push({iterations,residual:beta/bnorm})
    if (beta<=rtol*bnorm) return result('converged')
    if (iterations>=max_iterations) return result('iteration_limit')
    const basis = [r.map(v => v/beta)], rotations = [], columns = []
    const g = [[beta,0]]
    for (let j=0; j<restart && iterations<max_iterations; j++) {
      const v = apply(basis[j])
      iterations++
      matvecs++
      const h = array(j+1,() => [0,0])
      for (let pass=0; pass<2; pass++) {
        for (let i=0; i<=j; i++) {
          const coeff = inner(basis[i],v)
          h[i] = add(h[i],coeff)
          axpy(v,scale(coeff,-1),basis[i])
        }
      }
      const length = Math.sqrt(inner(v,v)[0])
      h.push([length,0])
      for (let i=0; i<j; i++) {
        [h[i],h[i+1]] = rotate(rotations[i],h[i],h[i+1])
      }
      const a = Math.sqrt(abs2(h[j])), total = Math.hypot(a,length)
      if (!(total>0 && Number.isFinite(total))) return result('breakdown')
      const phase = a===0 ? [1,0] : scale(h[j],1/a)
      const rotation = {c:a/total,s:scale(phase,length/total)}
      rotations.push(rotation)
      h[j] = scale(phase,total)
      columns.push(h)
      const pair = rotate(rotation,g[j],[0,0])
      g[j] = pair[0]
      g[j+1] = pair[1]
      if (Math.sqrt(abs2(g[j+1]))<=rtol*bnorm || length===0) break
      basis.push(v.map(t => t/length))
    }
    for (let i=columns.length-1; i>=0; i--) {
      const y = divide(g[i],columns[i][i])
      axpy(x,y,basis[i])
      for (let j=0; j<i; j++) g[j] = sub(g[j],mul(columns[i][j],y))
    }
  }
}

// Apply G(r) = exp(ikr)/r³ [(t²−1+it)I + (3−t²−3it) uuᵀ], t=kr.
// Work in pitch units with moments divided by pitch³. Pair symmetry
// shares the interaction tensor without storing a table of pair blocks.
function operator(sites,kd) {
  const p = new Float64Array(6*sites.length)
  return E => {
    const y = E.slice()
    for (let i=0; i<sites.length; i++) {
      const [a,b] = sites[i].alpha
      for (let l=6*i; l<6*i+6; l+=2) {
        p[l] = a*E[l]-b*E[l+1]
        p[l+1] = a*E[l+1]+b*E[l]
      }
    }
    const u = [0,0,0]
    for (let i=0; i<sites.length; i++) for (let j=0; j<i; j++) {
      for (let l=0; l<3; l++) u[l] = sites[i].ijk[l]-sites[j].ijk[l]
      const r = Math.hypot(u[0],u[1],u[2]), t = kd*r
      for (let l=0; l<3; l++) u[l] /= r
      const c = Math.cos(t)/r**3, s = Math.sin(t)/r**3
      const ar = c*(t*t-1)-s*t, ai = s*(t*t-1)+c*t
      const br = c*(3-t*t)+3*s*t, bi = s*(3-t*t)-3*c*t
      for (let pass=0; pass<2; pass++) {
        const source = pass===0 ? 6*i : 6*j
        const target = pass===0 ? 6*j : 6*i
        let re = 0, im = 0
        for (let l=0; l<3; l++) {
          re += u[l]*p[source+2*l]
          im += u[l]*p[source+2*l+1]
        }
        for (let l=0; l<3; l++) {
          const x = p[source+2*l], z = p[source+2*l+1]
          y[target+2*l] -= ar*x-ai*z+u[l]*(br*re-bi*im)
          y[target+2*l+1] -= ar*z+ai*x+u[l]*(br*im+bi*re)
        }
      }
    }
    return y
  }
}

module.exports = function voxeliter({
  wavelength_nm,pitch_nm,cells,origin_nm=[0,0,0],background_n=1,
  direction=[0,0,1],polarization=[1,0,0],polar_nodes=12,azimuth_nodes=24,fields=false,
  rtol=1e-10,balance_rtol=1e-7,max_iterations=80,restart=12,max_cells=256
}) {
  check([wavelength_nm,pitch_nm,background_n].every(v => Number.isFinite(v) && v>0),
    'Expected positive lengths and real host index')
  check(Array.isArray(cells) && cells.length>0 && vector(origin_nm),'Expected cells and origin_nm')
  check(Number.isInteger(max_cells) && max_cells>=1 && max_cells<=1024,'Require 1 to 1024 max_cells')
  check(Number.isInteger(max_iterations) && max_iterations>=0 && max_iterations<=512 &&
    Number.isInteger(restart) && restart>=1 && restart<=64,'Invalid iteration or restart budget')
  check(Number.isFinite(rtol) && rtol>0 && rtol<1 && Number.isFinite(balance_rtol) &&
    balance_rtol>=0,'Invalid residual tolerances')
  check(Number.isInteger(polar_nodes) && polar_nodes>=2 && polar_nodes<=96 &&
    Number.isInteger(azimuth_nodes) && azimuth_nodes>=3 && azimuth_nodes<=192,
    'Expected 2 to 96 polar and 3 to 192 azimuthal nodes')
  check(typeof fields==='boolean','Expected boolean fields')
  const unit = incident(direction,polarization)
  const count = cells.length
  const budget = {cells:count,unknowns:3*count,max_cells,max_iterations,restart,rtol,balance_rtol,
    pairs_per_matvec:count*(count-1)/2,basis_bytes:48*count*(restart+1)}
  if (count>max_cells) return {status:'over_budget',budget,iterations:0,matvecs:0,residual:null}

  const k = 2*pi*background_n/wavelength_nm, kd = k*pitch_nm
  const volume = pitch_nm**3
  const rhs = new Float64Array(6*count)
  const used = new Set()
  let max_internal_kd = 0
  const particles = cells.map(({ijk,n},i) => {
    check(vector(ijk) && ijk.every(Number.isSafeInteger) && !used.has(ijk.join(',')),
      'Expected distinct integer ijk positions')
    used.add(ijk.join(','))
    const r = ijk.map((v,j) => origin_nm[j]+pitch_nm*v)
    const eps = scale(epsilon(n),1/background_n**2)
    max_internal_kd = Math.max(max_internal_kd,kd*Math.sqrt(Math.hypot(...eps)))
    const contrast = sub(eps,[1,0])
    // alpha is the radiation-corrected volume polarizability / pitch³.
    const denom = sub(add(eps,[2,0]),mul([0,kd**3/(2*pi)],contrast))
    const f = 3/(4*pi*abs2(denom))
    const alpha = scale(mul(contrast,conj(denom)),f)
    const loss = 3*eps[1]*f*volume
    const E = unit.map(v => mul(v,phasor(k*dot(direction,r))))
    E.forEach((z,j) => rhs.set(z,6*i+2*j))
    return {r,ijk,alpha,loss,E}
  })
  const {x:solution,...info} = gmres(operator(particles,kd),rhs,rtol,max_iterations,restart)
  const summary = {method:'matrix-free cubic dipoles / restarted GMRES',budget,...info,
    diagnostics:{host_kd:kd,max_internal_kd,volume_nm3:count*volume}}
  if (info.status!=='converged') return summary
  let extinction_nm2 = 0, absorption_nm2 = 0
  const moments = particles.map(({ijk,r,alpha,E,loss},i) => {
    const exciting = array(3,j => [solution[6*i+2*j],solution[6*i+2*j+1]])
    const moment_nm3 = exciting.map(v => scale(mul(alpha,v),volume))
    const absorbed = 4*pi*k*loss*norm2(exciting)
    absorption_nm2 += absorbed
    E.forEach((e,l) => {
      extinction_nm2 += 4*pi*k*mul(conj(e),moment_nm3[l])[1]
    })
    return {ijk,center_nm:r,exciting,moment_nm3,absorption_nm2:absorbed}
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
  const power_scale = Math.max(Math.abs(extinction_nm2),scattering_nm2+absorption_nm2)
  check(Number.isFinite(balance_error_nm2),'Nonfinite optical power')
  if (Math.abs(balance_error_nm2)>balance_rtol*power_scale) summary.status = 'power_unresolved'
  const result = {...summary,polar_nodes,azimuth_nodes,moments,extinction_nm2,absorption_nm2,
    scattering_nm2,balance_error_nm2}
  if (fields) result.far_field = far_field
  return result
}
