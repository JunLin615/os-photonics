'use strict'

// Dense complex matrices use interleaved real and imaginary columns.
const array = (n,f) => Array.from({length:n},(_,i) => f(i))
const matrix = (n,m=n) => array(n,() => new Float64Array(2*m))
const eye = n => {
  const I = matrix(n)
  for (let i=0; i<n; i++) I[i][2*i] = 1
  return I
}
const get = (v,i) => [v[i][0],v[i][1]]
const pi = Math.PI
const abs2 = ([x,y]) => x*x+y*y

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function product(a,b) {
  const out = matrix(a.length,b[0].length/2)
  for (let i=0; i<a.length; i++) {
    const row = out[i]
    for (let j=0; j<b.length; j++) {
      const x = a[i][2*j], y = a[i][2*j+1]
      if (x===0 && y===0) continue
      const v = b[j]
      for (let k=0; k<v.length; k+=2) {
        row[k] += x*v[k]-y*v[k+1]
        row[k+1] += x*v[k+1]+y*v[k]
      }
    }
  }
  return out
}

// a + (x+iy)b
function combine(a,b,x=1,y=0) {
  return a.map((row,i) => {
    const out = row.slice()
    for (let j=0; j<row.length; j+=2) {
      out[j] += x*b[i][j]-y*b[i][j+1]
      out[j+1] += x*b[i][j+1]+y*b[i][j]
    }
    return out
  })
}

// Pivoted elimination for one or more right hand sides.
function solve(a,b) {
  const n = a.length, width = 2*n+b[0].length
  const rows = a.map((v,i) => {
    const row = new Float64Array(width)
    row.set(v)
    row.set(b[i],2*n)
    return row
  })
  for (let i=0; i<n; i++) {
    const col = 2*i
    let pivot = i, best = 0
    for (let j=i; j<n; j++) {
      const norm = rows[j][col]**2+rows[j][col+1]**2
      if (norm>best) { best=norm; pivot=j }
    }
    check(best>1e-26 && Number.isFinite(best),'Unresolved modal system, change discretization')
    const row = rows[pivot]
    rows[pivot] = rows[i]
    rows[i] = row
    const u = row[col]/best, v = -row[col+1]/best
    for (let k=col+2; k<width; k+=2) {
      const real = row[k]*u-row[k+1]*v
      row[k+1] = row[k]*v+row[k+1]*u
      row[k] = real
    }
    for (let j=0; j<n; j++) {
      if (j===i) continue
      const r = rows[j], x = r[col], y = r[col+1]
      if (x===0 && y===0) continue
      for (let k=col+2; k<width; k+=2) {
        r[k] -= x*row[k]-y*row[k+1]
        r[k+1] -= x*row[k+1]+y*row[k]
      }
    }
  }
  return rows.map(row => row.slice(2*n))
}

function permittivity(n) {
  if (Number.isFinite(n)) n = [n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) &&
    n[0]>0 && n[1]>=0,'Expected passive index n or [n,k]')
  const [r,k] = n
  return [r*r-k*k,2*r*k]
}

function sinc(m,n) {
  if (m===0) return 1
  if (m%n===0) return 0
  const x = pi*m/n
  return Math.sin(x)/x
}

// Integrate each piecewise-constant pixel exactly over the centered cell.
function convolution(pixels,orders,dx,dy) {
  const ny = pixels.length, nx = pixels[0].length
  const cache = new Map()
  function coefficient(m,n) {
    const key = m+','+n
    if (cache.has(key)) return cache.get(key)
    let a=0, b=0
    pixels.forEach((row,j) => row.forEach(([x,y],i) => {
      const phase = -2*pi*(m*((i+0.5)/nx-0.5+dx)+n*((j+0.5)/ny-0.5+dy))
      const c = Math.cos(phase), s = Math.sin(phase)
      a += x*c-y*s
      b += x*s+y*c
    }))
    const f = sinc(m,nx)*sinc(n,ny)/(nx*ny)
    const value = [a*f,b*f]
    cache.set(key,value)
    return value
  }
  const eps = matrix(orders.length)
  orders.forEach((u,i) => orders.forEach((v,j) =>
    eps[i].set(coefficient(u.m-v.m,u.n-v.n),2*j)))
  return eps
}

// State [E,g], g=(Hy,-Hx) in vacuum impedance units. The positive
// propagation branch satisfies g = (q I + K K^T/q) E.
function exterior(index,orders) {
  const N = orders.length
  const Y = matrix(2*N)
  const q = orders.map(({K},i) => {
    const t = index**2-K[0]**2-K[1]**2
    check(Math.abs(t)>1e-12,'Exterior grazing order unresolved')
    const root = Math.sqrt(Math.abs(t)), component = t>0 ? 0 : 1
    for (let a=0; a<2; a++) for (let b=0; b<2; b++) {
      Y[i+a*N][2*(i+b*N)+component] = (a===b ? root : 0)+Math.sign(t)*K[a]*K[b]/root
    }
    return t>0 ? [root,0] : [0,root]
  })
  return {Y,q}
}

function polarization(v) {
  check(Array.isArray(v) && v.length===2,'Expected incident Ex,Ey')
  const p = v.map(x => Number.isFinite(x) ? [x,0] : x)
  check(p.every(z => Array.isArray(z) && z.length===2 && z.every(Number.isFinite)),
    'Invalid complex polarization')
  const norm = Math.hypot(...p.flat())
  check(norm>0 && Number.isFinite(norm),'Zero or unresolved polarization')
  return p.map(z => z.map(x => x/norm))
}

function dissipation(eps,E) {
  const D = product(eps,E)
  return E.reduce((sum,[x,y],i) => sum+x*D[i][1]-y*D[i][0],0)
}

function power(E,g,i,N,flux) {
  return [i,i+N].reduce((s,j) => s+E[j][0]*g[j][0]+E[j][1]*g[j][1],0)/flux
}

// Rotate tangential fields into full transverse p,s amplitudes, retaining
// the same positive tangential p direction for incident and reflected waves.
function transverse([x,y],cosine,c,s) {
  return [x.map((v,j) => (c*v+s*y[j])/cosine),x.map((v,j) => c*y[j]-s*v)]
}

// Analyzer (-conj(s),conj(p)) for a unit transverse incident Jones vector.
function converted([x,y],[a,b]) {
  return abs2([a[0]*y[0]-a[1]*y[1]-b[0]*x[0]+b[1]*x[1],
    a[0]*y[1]+a[1]*y[0]-b[0]*x[1]-b[1]*x[0]])
}

function medium(indices,orders,dx,dy) {
  const N = orders.length
  const pixels = indices.map(row => row.map(permittivity))
  const eps = convolution(pixels,orders,dx,dy)
  // Exact one-dimensional limits admit an unambiguous normal axis.
  // Only for that component use the inverse Fourier rule for epsilon E.
  const same = (a,b) => a[0]===b[0] && a[1]===b[1]
  const invariantY = pixels.every(row => row.every((p,i) => same(p,pixels[0][i])))
  const invariantX = pixels.every(row => row.every(p => same(p,row[0])))
  const electric = [eps,eps]
  if (invariantX!==invariantY) {
    const inverse = pixels.map(row => row.map(([x,y]) => {
      const d = x*x+y*y
      return [x/d,-y/d]
    }))
    electric[invariantY ? 0 : 1] = solve(convolution(inverse,orders,dx,dy),eye(N))
  }
  const I = eye(2*N)
  const div = matrix(N,2*N), grad = matrix(2*N,N)
  const B = matrix(2*N)
  orders.forEach(({K},i) => {
    const perp = [-K[1],K[0]]
    for (let a=0; a<2; a++) {
      div[i][2*(i+a*N)] = K[a]
      grad[i+a*N][2*i] = K[a]
      B[i+a*N].set(electric[a][i],2*a*N)
      for (let b=0; b<2; b++) B[i+a*N][2*(i+b*N)] -= perp[a]*perp[b]
    }
  })
  const longitudinal = solve(eps,div)
  const A = combine(I,product(grad,longitudinal),-1)

  return {A,B,eps,electric,longitudinal,patterned:!invariantX && !invariantY}
}

function run({
  wavelength_nm,period_nm,period_y_nm=period_nm,thickness_nm,indices,shift_x_nm,shift_y_nm,layers,
  incident_n=1,substrate_n=1,
  polarization:input=[1,0],angle_deg=0,azimuth_deg=0,harmonics=1,slices=32
}) {
  check([wavelength_nm,period_nm,period_y_nm,incident_n,substrate_n]
    .every(v => Number.isFinite(v) && v>0),'Expected positive lengths and real exterior indices')
  check(Number.isFinite(angle_deg) && Math.abs(angle_deg)<90 && Number.isFinite(azimuth_deg),
    'Require |angle_deg| < 90 and finite azimuth_deg')
  check(Number.isInteger(harmonics) && harmonics>=0 && harmonics<=3,
    'Require 0 to 3 harmonics per transverse axis')
  check(Number.isInteger(slices) && slices>=1 && slices<=128,'Require 1 to 128 slices')
  if (layers!==undefined) {
    check([indices,thickness_nm,shift_x_nm,shift_y_nm].every(v => v===undefined),
      'Choose one profile or layers')
  }
  const profiles = layers===undefined ? [{indices,thickness_nm,shift_x_nm,shift_y_nm}] : layers
  check(Array.isArray(profiles) && profiles.length>0 && profiles.length<=slices,
    'Require at least one slice per layer')
  for (const l of profiles) {
    check(l && Number.isFinite(l.thickness_nm) && l.thickness_nm>0 &&
      [l.shift_x_nm,l.shift_y_nm].every(v => v===undefined || Number.isFinite(v)),
      'Require positive thickness_nm and finite profile shifts')
    check([l.slices,l.period_nm,l.period_y_nm].every(v => v===undefined),
      'Set common periods and total slices at top level')
    const a = l.indices
    check(Array.isArray(a) && Array.isArray(a[0]) && a[0].length>0 &&
      a.every(row => Array.isArray(row) && row.length===a[0].length),
      'Expected rectangular indices[y][x]')
  }
  const pol = polarization(input)
  const side = 2*harmonics+1, N = side*side, central = (N-1)/2
  const dx = wavelength_nm/period_nm, dy = wavelength_nm/period_y_nm
  check([dx,dy].every(v => Number.isFinite(v) && v>0),'Unresolved reciprocal lattice')
  const phi = (azimuth_deg%360)*pi/180
  const cp = Math.cos(phi), sp = Math.sin(phi)
  const kparallel = incident_n*Math.sin(angle_deg*pi/180)
  const sx = kparallel*cp, sy = kparallel*sp
  const orders = array(N,i => {
    const m = i%side-harmonics, n = Math.floor(i/side)-harmonics
    return {m,n,K:[sx+m*dx,sy+n*dy]}
  })
  const front = exterior(incident_n,orders), back = exterior(substrate_n,orders)
  const depth = profiles.reduce((sum,l) => sum+l.thickness_nm,0)
  check(Number.isFinite(depth),'Nonfinite stack thickness')
  let used = 0, z = 0
  const layer_slices = [], layer_absorption = profiles.map(() => 0)
  const z_nm = [0]
  const media = profiles.map((layer,index) => {
    const end = z+layer.thickness_nm
    const limit = slices-(profiles.length-1-index)
    const count = Math.max(1,Math.min(limit,Math.round(slices*(end/depth)))-used)
    check(end>z,'Unresolved layer depth')
    const h = 2*pi*layer.thickness_nm/(wavelength_nm*count)
    check(Number.isFinite(h) && h>0,'Unresolved slice thickness')
    const dx = ((layer.shift_x_nm??0)%period_nm)/period_nm
    const dy = ((layer.shift_y_nm??0)%period_y_nm)/period_y_nm
    for (let j=1; j<=count; j++) z_nm.push(z+layer.thickness_nm*(j/count))
    z = end
    used += count
    layer_slices.push(count)
    return {...medium(layer.indices,orders,dx,dy),h,index,count}
  })

  // In k0-scaled z, E' = i A g and g' = i B E. Implicit midpoint
  // over one slice, terminated by g_right = Y E_right. Eliminate
  // g_left to solve E_right = P E_left, then update the input load.
  const I = eye(2*N)
  const steps = []
  let Y = back.Y
  for (let l=media.length-1; l>=0; l--) {
    const {A,B,h,count} = media[l], c = h/2
    const AB = product(A,B)
    const left = combine(I,AB,-c*c), right = combine(I,AB,c*c)
    for (let j=0; j<count; j++) {
      const P = solve(combine(left,product(A,Y),0,-h),right)
      steps.push({P,layer:media[l]})
      Y = combine(product(combine(Y,B,0,-c),P),B,0,-c)
    }
  }
  const incident = matrix(2*N,1)
  pol.forEach((v,i) => incident[central+i*N].set(v))
  const drive = product(front.Y,incident)
  const flux = power(incident,drive,central,N,1)
  check(flux>0 && Number.isFinite(flux),'Unresolved incident flux')
  let E = solve(combine(front.Y,Y),combine(drive,drive))
  const reflected = combine(E,incident,-1)
  const reflectedG = product(front.Y,reflected)
  let g = product(Y,E)
  const absorption = []
  for (const {P,layer} of steps.reverse()) {
    const {B,eps,electric,longitudinal,h,index} = layer, c = h/2
    const nextE = product(P,E)
    const sumE = combine(E,nextE)
    const nextG = combine(g,product(B,sumE),0,c)
    // Ez = -eps^-1 K^T g. A common sign does not affect dissipation.
    const sumZ = product(longitudinal,combine(g,nextG))
    const loss = dissipation(electric[0],sumE.slice(0,N))+dissipation(electric[1],sumE.slice(N))
      +dissipation(eps,sumZ)
    const fraction = h*loss/(4*flux)
    absorption.push(fraction)
    layer_absorption[index] += fraction
    E = nextE
    g = nextG
  }
  const transmittedG = product(back.Y,E)
  const spectrum = orders.map(({m,n,K},i) => ({
    m,n,kxy_over_k0:K,q_front:front.q[i],q_back:back.q[i],
    r_xy:[get(reflected,i),get(reflected,i+N)], t_xy:[get(E,i),get(E,i+N)],
    R:front.q[i][0] ? power(reflected,reflectedG,i,N,flux) : 0,
    T:back.q[i][0] ? power(E,transmittedG,i,N,flux) : 0
  }))
  const R = spectrum.reduce((s,o) => s+o.R,0)
  const T = spectrum.reduce((s,o) => s+o.T,0)
  const loss = absorption.reduce((s,x) => s+x,0)
  const balance_error = 1-R-T-loss
  const q0 = front.q[central][0], qt = back.q[central][0]
  const analyzer = polarization(transverse(pol,q0/incident_n,cp,sp))
  const reflectedPS = transverse(spectrum[central].r_xy,q0/incident_n,cp,sp)
  const cross_R = converted(reflectedPS,analyzer)*q0/flux
  const cross_T = qt===0 ? 0 :
    converted(transverse(spectrum[central].t_xy,qt/substrate_n,cp,sp),analyzer)*qt/flux
  const boundary_residual = Math.hypot(...combine(g,transmittedG,-1).map(row => Math.hypot(...row)))
  check([balance_error,cross_R,cross_T,boundary_residual].every(Number.isFinite),
    'Nonfinite solution, change grid or materials')
  // Distance from the shifted origin to the closest lattice point
  // beyond the retained index square. In reciprocal space this is
  // the union of two sets of strips with independent reciprocal steps.
  const nearest = (x,step) => Math.abs(x-step*Math.round(x/step))
  const outside = (x,step) => Math.abs(x)>=(harmonics+1)*step ? nearest(x,step) :
    (harmonics+1)*step-Math.abs(x)
  const omitted = Math.min(Math.hypot(outside(sx,dx),nearest(sy,dy)),
    Math.hypot(nearest(sx,dx),outside(sy,dy)))
  const radius = Math.max(incident_n,substrate_n)
  const warnings = ['refinement_required']
  if (omitted<=radius+1e-12) warnings.push('incomplete_order_coverage')
  else if (orders.some(({m,n,K}) => Math.max(Math.abs(m),Math.abs(n))===harmonics &&
    Math.hypot(...K)<=radius)) warnings.push('no_evanescent_margin')
  if (harmonics===0) warnings.push('transverse_average_only')
  if (media.some(l => l.patterned)) warnings.push('direct_transverse_factorization')
  return {method:'vector Fourier Maxwell / implicit midpoint',harmonics,slices,
    R,T,A:loss,cross_R,cross_T,balance_error,boundary_residual,warnings,
    period_nm,period_y_nm,nearest_omitted_kxy_norm:omitted,
    orders:spectrum,absorption,layer_absorption,layer_slices,z_nm}
}

function compare(a,b) {
  const match = new Map(b.orders.map(o => [o.m+','+o.n,o]))
  const orders = []
  for (const left of a.orders) {
    const right = match.get(left.m+','+left.n)
    for (const [side,q,amp,power] of [
      ['front','q_front','r_xy','R'],['back','q_back','t_xy','T']
    ]) {
      if (left[q][0]===0) continue
      const delta = right[amp].map((z,i) => z.map((v,j) => v-left[amp][i][j]))
      orders.push({m:left.m,n:left.n,side,delta_xy:delta,
        amplitude_change:Math.hypot(...delta.flat()),power_change:Math.abs(right[power]-left[power])})
    }
  }
  const changes = {}
  for (const key of ['R','T','A','cross_R','cross_T']) changes[key] = Math.abs(b[key]-a[key])
  const layer_changes = a.layer_absorption.map((v,i) => Math.abs(v-b.layer_absorption[i]))
  return {orders,changes,layer_changes,
    max_power_change:Math.max(...layer_changes,...Object.values(changes),...orders.map(o => o.power_change)),
    max_amplitude_change:Math.max(...orders.map(o => o.amplitude_change))}
}

module.exports = function lattice(input) {
  const base = run(input)
  if (input.refinement===undefined) return base
  check(input.refinement && typeof input.refinement==='object','Expected refinement settings')
  const {harmonics,slices} = input.refinement
  check(harmonics>base.harmonics && slices>base.slices,'Increase both harmonics and slices')
  const higherM = run({...input,harmonics})
  const higherZ = run({...input,slices})
  const fine = run({...input,harmonics,slices})
  const grids = [base,higherM,higherZ,fine].map(g => ({
    harmonics:g.harmonics,slices:g.slices,R:g.R,T:g.T,A:g.A,cross_R:g.cross_R,
    cross_T:g.cross_T,balance_error:g.balance_error,boundary_residual:g.boundary_residual,
    warnings:g.warnings
  }))
  base.refinement = {grids,
    fourier:compare(higherZ,fine),axial:compare(higherM,fine),
    all_propagating_orders:grids.every(g => !g.warnings.includes('incomplete_order_coverage'))}
  return base
}
