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

function inverse(matrix) {
  const n = matrix.length
  const augmented = matrix.map((row,i) =>
    row.concat(array(n,j => i===j ? [1,0] : zero), [zero]))
  return reduce(augmented).map(row => row.slice(0,n))
}

function reciprocal([a,b]) {
  return scale([a,-b],1/(a*a+b*b))
}

function product(a,b) {
  return a.map(row => array(b[0].length,j =>
    row.reduce((s,v,k) => add(s,mul(v,b[k][j])),zero)))
}

// Im(v* M v) for complex Fourier matrices including lateral phase.
function imaginaryForm(matrix,v) {
  let sum = 0
  for (let i=0; i<v.length; i++) {
    for (let j=0; j<v.length; j++) {
      const [x,y] = mul(matrix[i][j],v[j])
      sum += v[i][0]*y-v[i][1]*x
    }
  }
  return sum
}

function layerMatrix({fill,ridge_n,groove_n,shift_nm=0},period,kx) {
  check(Number.isFinite(fill) && fill>=0 && fill<=1, 'Require fill in [0,1]')
  check(Number.isFinite(shift_nm),'Expected finite shift_nm')
  const shift = (shift_nm%period)/period
  const ridge = permittivity(ridge_n), groove = permittivity(groove_n)
  const n = kx.length
  // Both convolutions use the same absolute origin before inversion.
  function convolution(a,b) {
    return array(n,i => array(n,j => {
      if (i===j) return add(scale(a,fill),scale(b,1-fill))
      const t = Math.PI*(i-j)
      const coef = scale(sub(a,b),fill===1 ? 0 : Math.sin(t*fill)/t)
      return mul(coef,[Math.cos(2*t*shift),-Math.sin(2*t*shift)])
    }))
  }
  const B = convolution(reciprocal(ridge),reciprocal(groove))
  const C = inverse(convolution(ridge,groove))
  const Q = array(n,i => array(n,j =>
    sub(i===j ? [1,0] : zero,scale(C[i][j],kx[i]*kx[j]))))
  const Binv = inverse(B)
  return {B,Q,Binv,D:product(Binv,Q),lossy:ridge[1]!==0 || groove[1]!==0}
}

module.exports = function tm({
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
  const flux = front[harmonics][0]/incident_n**2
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

  const blocks = []
  for (let z=0; z<=slices; z++) {
    const exterior = z===0 ? front : z===slices ? back : null
    const weight = exterior ? 0.5 : 1
    const left = elements[z-1], right = elements[z]
    const {D,h,Binv} = right ?? left
    const boundary = left && right && left!==right
    // At a step, continuity of B H' gives distinct B_left/h_left and
    // B_right/h_right off-diagonal blocks. Scale the equation on the left
    // by h_right B_right^-1 to normalize the upper block to I.
    let previous = blocks[z-1]
    let coupling, leftMass
    if (boundary) {
      coupling = product(Binv,left.B).map(row => row.map(x => scale(x,h/left.h)))
      leftMass = product(Binv,left.Q)
      previous = product(coupling,previous)
    }
    const rows = array(n, i => {
      const row = array(n, j => {
        let a
        if (boundary) {
          a = add(scale(D[i][j],h*h/2),scale(leftMass[i][j],h*left.h/2))
          a = sub(a,coupling[i][j])
          if (i===j) a = sub(a,[1,0])
        } else {
          a = scale(D[i][j],weight*h*h)
          if (i===j) a = sub(a,[2*weight,0])
        }
        if (exterior) {
          const index = z===0 ? incident_n : substrate_n
          const radiation = mul([0,h/index**2],exterior[j])
          a = add(a,mul(Binv[i][j],radiation))
        }
        return previous ? sub(a,previous[i][j]) : a
      })
      const rhs = previous ? scale(previous[i][n],-1) : mul([0,2*h*flux],Binv[i][harmonics])
      return row.concat(array(n, j => i===j ? [1,0] : zero), [rhs])
    })
    blocks.push(reduce(rows))
  }

  const Hy = []
  const absorption = [], layer_absorption = profiles.map(() => 0)
  for (let z=slices; z>=0; z--) {
    Hy[z] = blocks[z].map(row => {
      let a = row[n]
      if (z<slices) {
        for (let j=0; j<n; j++) a = sub(a,mul(row[j],Hy[z+1][j]))
      }
      return a
    })
    // The discrete dissipated power includes both components of grad H.
    // Assign half of each endpoint's transverse term to its adjacent slice.
    if (z<slices) {
      const {Q,B,h,index,lossy} = elements[z]
      absorption[z] = 0
      if (lossy) {
        const diff = Hy[z].map((v,i) => sub(Hy[z+1][i],v))
        const transverse = (imaginaryForm(Q,Hy[z])+imaginaryForm(Q,Hy[z+1]))*h/2
        absorption[z] = (transverse-imaginaryForm(B,diff)/h)/flux
        layer_absorption[index] += absorption[z]
      }
    }
  }

  const orders = array(n, i => {
    const r_H = sub(Hy[0][i], i===harmonics ? [1,0] : zero)
    const t_H = Hy[slices][i]
    const yf = scale(front[i],1/(incident_n**2*flux))
    const yb = scale(back[i],1/(substrate_n**2*flux))
    // Report fixed +x electric amplitudes too. Reflection reverses kz.
    const r = scale(mul(yf,r_H),-1)
    const t = mul(yb,t_H)
    return {m:i-harmonics, kx_over_k0:kx[i], q_front:front[i], q_back:back[i],
      r_H,t_H,r,t, R:abs2(r_H)*yf[0], T:abs2(t_H)*yb[0]}
  })
  const R = orders.reduce((s,o) => s+o.R,0)
  const T = orders.reduce((s,o) => s+o.T,0)
  const A = absorption.reduce((s,a) => s+a,0)
  const balance_error = 1-R-T-A
  check(Number.isFinite(balance_error), 'Nonfinite result, check scales and discretization')
  const result = {method:'TM Fourier inverse rule / lumped linear elements', harmonics,slices,
    R,T,A,balance_error,orders}
  if (layers!==undefined) Object.assign(result,{layer_absorption,layer_slices})
  if (fields) {
    Object.assign(result,{Hy,absorption})
    if (layers===undefined) result.dz_nm = thickness_nm/slices
    else result.z_nm = z_nm
  }
  return result
}
