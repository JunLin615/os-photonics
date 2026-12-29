'use strict'

// Fourier Galerkin in x, lumped linear elements in z. Lengths below
// are scaled by the vacuum wave number. Each complex number is [re, im].
const add = ([a,b], [c,d]) => [a+c, b+d]
const sub = ([a,b], [c,d]) => [a-c, b-d]
const mul = ([a,b], [c,d]) => [a*c-b*d, a*d+b*c]
const scale = ([a,b], x) => [a*x, b*x]
const abs2 = ([a,b]) => a*a+b*b
const array = (n, fn) => Array.from({length:n}, (_,j) => fn(j))
const zero = [0,0]

function check(ok, message) {
  if (!ok) throw new RangeError(message)
}

function permittivity(n) {
  if (Number.isFinite(n)) n = [n,0]
  check(Array.isArray(n) && n.length === 2 && n.every(Number.isFinite) &&
    n[0] > 0 && n[1] >= 0, 'Use passive indices n or [n,k] with n>0 and k>=0')
  return mul(n,n)
}

// Reduce an augmented block [D | I | b] to [I | inverse(D) | inverse(D)b].
function reduce(rows) {
  const n = rows.length
  for (let i=0; i<n; i++) {
    let p = i
    for (let j=i+1; j<n; j++) {
      if (abs2(rows[j][i]) > abs2(rows[p][i])) p = j
    }
    const pivot = rows[p][i]
    check(abs2(pivot) > 1e-26, 'Singular slice block, change discretization')
    const inv = scale([pivot[0],-pivot[1]], 1/abs2(pivot))
    const temp = rows[p]
    rows[p] = rows[i]
    rows[i] = temp
    for (let k=i+1; k<=2*n; k++) rows[i][k] = mul(inv, rows[i][k])
    for (let j=0; j<n; j++) {
      if (i === j) continue
      const factor = rows[j][i]
      for (let k=i+1; k<=2*n; k++) {
        rows[j][k] = sub(rows[j][k], mul(factor,rows[i][k]))
      }
    }
  }
  return rows.map(row => row.slice(n))
}

function outgoing(n, kx) {
  const q2 = n*n-kx*kx
  return q2 >= 0 ? [Math.sqrt(q2),0] : [0,Math.sqrt(-q2)]
}

function layerMatrix(profile,period,kx) {
  const {fill,ridge_n,groove_n,shift_nm=0} = profile
  check(Number.isFinite(fill) && fill>=0 && fill<=1, 'Require fill in [0,1]')
  check(Number.isFinite(shift_nm),'Expected finite shift_nm')
  const ridge = permittivity(ridge_n), groove = permittivity(groove_n)
  const shift = (shift_nm%period)/period
  const n = kx.length
  // Translation multiplies the +m Fourier coefficient by exp(-i 2 pi m dx/P).
  // The translated indicator is Hermitian even when the layer is lossy.
  const indicator = array(2*n-1,k => {
    const a = Math.PI*(k-(n-1))
    if (a===0) return [fill,0]
    const value = fill===1 ? 0 : Math.sin(a*fill)/a
    return scale([Math.cos(2*a*shift),-Math.sin(2*a*shift)],value)
  })
  const Q = array(n,i => array(n,j => {
    if (i===j) return sub(add(scale(ridge,fill),scale(groove,1-fill)),[kx[i]**2,0])
    return mul(sub(ridge,groove),indicator[i-j+n-1])
  }))
  // Re(E* Im(epsilon) E), using the convolution of material loss.
  // Taking the imaginary part of individual Q entries fails for shifted ridges.
  function density(E) {
    if (ridge[1]===0 && groove[1]===0) return 0
    let loss = 0
    for (let i=0; i<n; i++) {
      loss += abs2(E[i])*(fill*ridge[1]+(1-fill)*groove[1])
      for (let j=0; j<i; j++) {
        const z = mul(indicator[i-j+n-1],E[j])
        loss += 2*(ridge[1]-groove[1])*(E[i][0]*z[0]+E[i][1]*z[1])
      }
    }
    return loss
  }
  return {Q,density}
}

module.exports = function grating({
  wavelength_nm, period_nm, thickness_nm, fill, ridge_n, groove_n, shift_nm, layers,
  incident_n=1, substrate_n=1, angle_deg=0, harmonics=4, slices=80, fields=false
}) {
  check([wavelength_nm,period_nm,incident_n,substrate_n]
    .every(v => Number.isFinite(v) && v > 0), 'Positive finite lengths and exterior indices required')
  check(Number.isFinite(angle_deg) && Math.abs(angle_deg)<90, 'Require |angle_deg| < 90')
  check(Number.isInteger(harmonics) && harmonics >= 0 && harmonics <= 16,
    'Require harmonics from 0 to 16')
  check(Number.isInteger(slices) && slices >= 1 && slices <= 1024, 'Require 1 to 1024 slices')
  check(typeof fields === 'boolean', 'fields must be boolean')
  if (layers!==undefined) {
    check([thickness_nm,fill,ridge_n,groove_n,shift_nm].every(v => v===undefined),
      'Choose either a flat profile or layers')
  }
  const profiles = layers===undefined ? [{thickness_nm,fill,ridge_n,groove_n,shift_nm}] : layers
  check(Array.isArray(profiles) && profiles.length>0 && profiles.length<=slices,
    'Require at least one slice per layer')
  for (const layer of profiles) {
    check(layer && Number.isFinite(layer.thickness_nm) && layer.thickness_nm>0,
      'Positive finite layer thickness required')
    check(layer.slices===undefined && layer.period_nm===undefined,
      'Set the common period_nm and total slices at the top level')
  }
  const depth = profiles.reduce((s,p) => s+p.thickness_nm,0)
  check(Number.isFinite(depth),'Total thickness overflow')
  const n = 2*harmonics+1
  const kx0 = incident_n*Math.sin(angle_deg*Math.PI/180)
  const kx = array(n, i => kx0 + (i-harmonics)*wavelength_nm/period_nm)
  const front = kx.map(x => outgoing(incident_n,x))
  const back = kx.map(x => outgoing(substrate_n,x))
  const flux = front[harmonics][0]
  check(flux > 0, 'Grazing input is unresolved')

  // Align nodes to all layer interfaces. Preserve the total slice count
  // and allocate by rounded cumulative depth, reserving one per layer.
  const elements = [], z_nm = [0], layer_slices = []
  let start = 0
  profiles.forEach((profile,index) => {
    const end = start+profile.thickness_nm
    const last = Math.min(slices-(profiles.length-index-1),
      Math.max(elements.length+1,Math.round((end/depth)*slices)))
    const count = last-elements.length
    const h = (2*Math.PI*profile.thickness_nm/wavelength_nm)/count
    check(end>start && h>0 && Number.isFinite(h),'Unresolved layer thickness')
    const element = {...layerMatrix(profile,period_nm,kx),h,index}
    for (let j=1; j<=count; j++) {
      elements.push(element)
      z_nm.push(start+profile.thickness_nm*(j/count))
    }
    layer_slices.push(count)
    start = end
  })

  // At a material step each neighbor contributes -I/h + h Q/2
  // to the diagonal block. Scale the row by the right element length
  // to retain identity superdiagonals in the block elimination.
  const blocks = []
  for (let z=0; z<=slices; z++) {
    const exterior = z===0 ? front : z===slices ? back : null
    const left = elements[z-1], right = elements[z]
    const h = (right ?? left).h
    const ratio = left ? h/left.h : 0
    const previous = blocks[z-1]
    const rows = array(n, i => {
      const row = array(n, j => {
        let a = left ? scale(left.Q[i][j],left.h*h/2) : zero
        if (right) a = add(a,scale(right.Q[i][j],right.h*h/2))
        if (i===j) {
          a = sub(a,[ratio+(right ? 1 : 0),0])
          if (exterior) a = add(a,mul([0,h],exterior[i]))
        }
        return previous ? sub(a,scale(previous[i][j],ratio)) : a
      })
      const rhs = previous ? scale(previous[i][n],-ratio) : [0,i===harmonics ? 2*h*flux : 0]
      return row.concat(array(n, j => i===j ? [1,0] : zero), [rhs])
    })
    blocks.push(reduce(rows))
  }

  const Ey = []
  const absorption = [], layer_absorption = profiles.map(() => 0)
  for (let z=slices; z>=0; z--) {
    Ey[z] = blocks[z].map(row => {
      let a = row[n]
      if (z<slices) {
        for (let j=0; j<n; j++) a = sub(a,mul(row[j],Ey[z+1][j]))
      }
      return a
    })
    // Count each half-element at an interface with its own material loss.
    absorption[z] = 0
    for (const e of [elements[z-1],elements[z]]) {
      if (!e) continue
      const fraction = e.density(Ey[z])*e.h/(2*flux)
      absorption[z] += fraction
      layer_absorption[e.index] += fraction
    }
  }

  const orders = array(n, i => {
    const r = sub(Ey[0][i], i===harmonics ? [1,0] : zero)
    const t = Ey[slices][i]
    return {m:i-harmonics, kx_over_k0:kx[i], q_front:front[i], q_back:back[i], r,t,
      R:abs2(r)*front[i][0]/flux, T:abs2(t)*back[i][0]/flux}
  })
  const R = orders.reduce((s,o) => s+o.R,0)
  const T = orders.reduce((s,o) => s+o.T,0)
  const A = absorption.reduce((s,a) => s+a,0)
  const balance_error = 1-R-T-A
  check(Number.isFinite(balance_error), 'Nonfinite result, check scales and discretization')
  const result = {method:'TE Fourier Galerkin / lumped linear elements', harmonics,slices,
    R,T,A,balance_error,orders}
  if (layers!==undefined) Object.assign(result,{layer_absorption,layer_slices})
  if (fields) {
    Object.assign(result,{Ey,absorption})
    if (layers===undefined) result.dz_nm = thickness_nm/slices
    else result.z_nm = z_nm
  }
  return result
}
