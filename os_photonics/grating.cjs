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

module.exports = function grating({
  wavelength_nm, period_nm, thickness_nm, fill, ridge_n, groove_n,
  incident_n=1, substrate_n=1, angle_deg=0, harmonics=4, slices=80, fields=false
}) {
  check([wavelength_nm,period_nm,thickness_nm,incident_n,substrate_n]
    .every(v => Number.isFinite(v) && v > 0), 'Positive finite lengths and exterior indices required')
  check(Number.isFinite(angle_deg) && Math.abs(angle_deg)<90, 'Require |angle_deg| < 90')
  check(Number.isFinite(fill) && fill >= 0 && fill <= 1, 'Require fill in [0,1]')
  check(Number.isInteger(harmonics) && harmonics >= 0 && harmonics <= 16,
    'Require harmonics from 0 to 16')
  check(Number.isInteger(slices) && slices >= 1 && slices <= 1024, 'Require 1 to 1024 slices')
  check(typeof fields === 'boolean', 'fields must be boolean')
  const ridge = permittivity(ridge_n)
  const groove = permittivity(groove_n)
  const h = (2*Math.PI*thickness_nm/wavelength_nm)/slices
  const n = 2*harmonics+1
  const kx0 = incident_n*Math.sin(angle_deg*Math.PI/180)
  const kx = array(n, i => kx0 + (i-harmonics)*wavelength_nm/period_nm)
  const front = kx.map(x => outgoing(incident_n,x))
  const back = kx.map(x => outgoing(substrate_n,x))
  const flux = front[harmonics][0]
  check(flux > 0, 'Grazing input is unresolved')

  // The centered binary profile has real, even indicator coefficients.
  const Q = array(n, i => array(n, j => {
    if (i === j) return sub(add(scale(ridge,fill), scale(groove,1-fill)), [kx[i]**2,0])
    const a = Math.PI*(i-j)
    return scale(sub(ridge,groove), fill === 1 ? 0 : Math.sin(a*fill)/a)
  }))

  // Off-diagonal blocks are I. Eliminate the preceding node, retaining
  // inverse blocks for back substitution. Outgoing DtN terms are i*h*q.
  const blocks = []
  for (let z=0; z<=slices; z++) {
    const exterior = z===0 ? front : z===slices ? back : null
    const weight = exterior ? 0.5 : 1
    const previous = blocks[z-1]
    const rows = array(n, i => {
      const row = array(n, j => {
        let a = scale(Q[i][j], weight*h*h)
        if (i===j) {
          a = sub(a,[2*weight,0])
          if (exterior) a = add(a,mul([0,h],exterior[i]))
        }
        return previous ? sub(a,previous[i][j]) : a
      })
      const rhs = previous ? scale(previous[i][n],-1) : [0,i===harmonics ? 2*h*flux : 0]
      return row.concat(array(n, j => i===j ? [1,0] : zero), [rhs])
    })
    blocks.push(reduce(rows))
  }

  const Ey = []
  const absorption = []
  for (let z=slices; z>=0; z--) {
    Ey[z] = blocks[z].map(row => {
      let a = row[n]
      if (z<slices) {
        for (let j=0; j<n; j++) a = sub(a,mul(row[j],Ey[z+1][j]))
      }
      return a
    })
    // Integrate Im(epsilon)|Ey|^2 over a period using Fourier orthogonality.
    let loss = 0
    for (let i=0; i<n; i++) {
      for (let j=0; j<n; j++) {
        loss += Q[i][j][1]*(Ey[z][i][0]*Ey[z][j][0]+Ey[z][i][1]*Ey[z][j][1])
      }
    }
    absorption[z] = loss*h*(z===0 || z===slices ? 0.5 : 1)/flux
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
  if (fields) Object.assign(result,{Ey, absorption, dz_nm:thickness_nm/slices})
  return result
}
