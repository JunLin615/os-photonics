'use strict'

// TE scalar volume integral in the (x,z) plane. Complex pairs are [re,im].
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

// i H0^(1)(u)/4 by power series for compact domains. On the diagonal,
// average the real part over an equal-area disk of dimensionless radius u.
// Keep Im G(0) = 1/4 to match radiation of the discrete line sources.
function green(u, self) {
  const log = Math.log(u/2)+0.5772156649015329
  let J = 0, Y = 0, term = 1, harmonic = 0
  for (let j=0; j<48; j++) {
    J += term
    Y += self ? term*(log-harmonic-0.5/(j+1))/(j+1) : term*(log-harmonic)
    term *= -u*u/(4*(j+1)**2)
    harmonic += 1/(j+1)
  }
  return [-Y/(2*pi), self ? 0.25 : J/4]
}

// Gaussian elimination with partial pivoting on [I - G V | E_inc].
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
    check(abs2(pivot)>1e-26, 'Unresolved near-singular volume integral')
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

module.exports = function finite({
  wavelength_nm, pitch_nm, indices, background_n=1, angle_deg=0, directions=128
}) {
  check([wavelength_nm,pitch_nm,background_n].every(v => Number.isFinite(v) && v>0),
    'Positive finite lengths and real background_n required')
  check(Number.isFinite(angle_deg) && Math.abs(angle_deg)<=360, 'Require |angle_deg| <= 360')
  check(Number.isInteger(directions) && directions>=4 && directions<=4096,
    'Require 4 to 4096 angular samples')
  check(Array.isArray(indices) && Array.isArray(indices[0]) && indices[0].length,
    'Expected a nonempty indices[z][x] grid')
  const nz = indices.length, nx = indices[0].length
  check(nx*nz<=256 && indices.every(row => Array.isArray(row) && row.length===nx),
    'Require a rectangular grid with at most 256 cells')
  const k0 = 2*pi/wavelength_nm
  const k = k0*background_n
  const step = k*pitch_nm
  check(step>0 && step*Math.max(1,Math.hypot(nx-1,nz-1))<=12,
    'Require positive background phase step and center separation <= 12 radians')
  const cells = array(nx*nz, i => ({
    x: step*((i%nx)-(nx-1)/2),
    z: step*(Math.floor(i/nx)-(nz-1)/2),
    V: scale(sub(epsilon(indices[Math.floor(i/nx)][i%nx]),[background_n**2,0]),
      (k0*pitch_nm)**2)
  }))

  function phase(cell, degrees) {
    const a = degrees*pi/180
    return cell.x*Math.sin(a)+cell.z*Math.cos(a)
  }
  const diagonal = green(step/Math.sqrt(pi),true)
  const rows = cells.map((c,i) => {
    const row = cells.map((other,j) => {
      const G = i===j ? diagonal : green(Math.hypot(c.x-other.x,c.z-other.z),false)
      return sub([i===j ? 1 : 0,0],mul(G,other.V))
    })
    row.push(phasor(phase(c,angle_deg)))
    return row
  })
  const field = solve(rows)
  const sources = cells.map((c,i) => mul(c.V,field[i]))
  const loss = cells.map((c,i) => c.V[1]*abs2(field[i])/k)

  function far(degrees) {
    let F = [0,0]
    for (let i=0; i<cells.length; i++) {
      F = add(F,mul(sources[i],phasor(-phase(cells[i],degrees))))
    }
    return {angle_deg:degrees,F,differential_nm_per_rad:abs2(F)/(8*pi*k)}
  }
  const far_field = array(directions,j => far(j*360/directions))
  const scattering_nm = far_field.reduce((s,f) => s+f.differential_nm_per_rad,0)*2*pi/directions
  const extinction_nm = far(angle_deg).F[1]/k
  const absorption_nm = loss.reduce((s,a) => s+a,0)
  const balance_error_nm = extinction_nm-scattering_nm-absorption_nm
  check(Number.isFinite(balance_error_nm),'Nonfinite solution, check indices and length scales')
  const grid = values => array(nz,j => values.slice(j*nx,(j+1)*nx))
  return {method:'TE volume integral, equal-area disk self term', Ey:grid(field),
    cell_absorption_nm:grid(loss),far_field,scattering_nm,extinction_nm,
    absorption_nm,balance_error_nm}
}
