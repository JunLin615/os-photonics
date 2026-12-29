'use strict'

const film = require('./film.cjs')
const {indexAt} = require('./materials.cjs')
const pi = Math.PI
const positive = x => Number.isFinite(x) && x>0
const sum = xs => xs.reduce((a,b) => a+b,0)
const maxDelta = (a,b) => Math.max(0,...a.map((x,j) => Math.abs(x-b[j])))
const powers = ['R','T','A']

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// A centered profile exchanges equal volumes of its two neighbors.
// Integrate the right-hand fraction over a slice rather than sampling
// an end point. The integral is exact for both supported profiles.
function geometry(layers,widths,profile,count) {
  const cells = [], cores = [], represented = layers.map(() => 0)
  let z = 0
  function append(d,left,right,f) {
    check(positive(d) && z+d>z,'Unresolved depth increment')
    cells.push({z_nm:z,thickness_nm:d,left,right,right_fraction:f})
    represented[left] += d*(1-f)
    represented[right] += d*f
    z += d
  }
  layers.forEach(({thickness_nm:d},i) => {
    const width = widths[i]??0
    const core = d-((widths[i-1]??0)+width)/2
    check(core>=0,'Overlapping transition zones at layer '+i)
    cores.push(core)
    if (core>0) append(core,i,i,0)
    if (width>0) for (let j=0; j<count; j++) {
      const u = (j+0.5)/count, h = pi/(2*count)
      const f = profile==='linear' ? u : (1-Math.cos(pi*u)*Math.sin(h)/h)/2
      append(width/count,i,i+1,f)
    }
  })
  const target = layers.map(l => l.thickness_nm)
  const thickness_error_nm = z-sum(target)
  const volume_error_nm = represented.map((v,i) => v-target[i])
  check(positive(z) && Math.abs(thickness_error_nm)<=1e-11*z &&
    represented.every((v,i) => Math.abs(volume_error_nm[i])<=1e-11*target[i]),
    'Thickness or inventory not resolved on this grid')
  return {cells,core_nm:cores,represented_nm:represented,total_nm:z,
    thickness_error_nm,volume_error_nm}
}

function epsilon([n,k]) {
  return [n*n-k*k,2*n*k]
}
function root([a,b]) {
  const major = Math.sqrt((Math.hypot(a,b)+Math.abs(a))/2)
  const minor = b/(2*major)
  return a>=0 ? [major,minor] : [minor,major]
}

function response(stack,wavelength_nm,cells,indices) {
  const eps = indices.map(epsilon)
  const weights = []
  const layers = cells.map(({thickness_nm,left,right,right_fraction:f}) => {
    if (left===right) {
      weights.push(0)
      return {thickness_nm,n:indices[left]}
    }
    const mixed = eps[left].map((v,i) => (1-f)*v+f*eps[right][i])
    weights.push(mixed[1] ? f*eps[right][1]/mixed[1] : 0)
    return {thickness_nm,n:root(mixed)}
  })
  const {r,t,R,T,A,balance_error,fields} = film({...stack,wavelength_nm,layers})
  const material_A = indices.map(() => 0)
  const core_A = indices.map(() => 0)
  const transition_A = indices.slice(1).map(() => 0)
  const cell_A = fields.map(({A},i) => {
    const {left,right} = cells[i]
    if (left===right) core_A[left] += A
    else transition_A[left] += A
    // Both components see the same effective electric field. Keep
    // roundoff from lossless cells in the flux residual only.
    if (eps[left][1] || eps[right][1]) {
      material_A[left] += (1-weights[i])*A
      material_A[right] += weights[i]*A
    }
    return A
  })
  return {r,t,R,T,A,balance_error,material_A,core_A,transition_A,
    loss_partition_error:A-sum(material_A),cell_A,cell_n:layers.map(l => l.n)}
}

function changes(a,b) {
  const amplitude = key => Math.hypot(...a[key].map((x,i) => x-b[key][i]))
  return {r:amplitude('r'),t:amplitude('t'),
    ...Object.fromEntries(powers.map(k => [k,Math.abs(a[k]-b[k])])),
    material_A:maxDelta(a.material_A,b.material_A),core_A:maxDelta(a.core_A,b.core_A),
    transition_A:maxDelta(a.transition_A,b.transition_A)}
}

module.exports = function intermix({stack,transition_nm,wavelengths_nm,
  profile='linear',tolerance=1e-5,max_slices=128}) {
  const layers = stack?.layers
  check(Array.isArray(layers) && layers.length>=2 && layers.length<=64 &&
    layers.every(l => l && positive(l.thickness_nm)) && stack.wavelength_nm===undefined,
    'Provide 2 to 64 positive-thickness film layers without fixed wavelength')
  check(Array.isArray(transition_nm) && transition_nm.length===layers.length-1 &&
    transition_nm.every(d => Number.isFinite(d) && d>=0),'One nonnegative width per buried interface')
  check(Array.isArray(wavelengths_nm) && wavelengths_nm.length>=1 && wavelengths_nm.length<=256 &&
    wavelengths_nm.every(positive),'Expected 1 to 256 positive wavelengths in nm')
  check(['linear','cosine'].includes(profile) && positive(tolerance) &&
    Number.isInteger(max_slices) && max_slices>=4 && max_slices<=512 &&
    (max_slices & (max_slices-1))===0,'Expected profile, positive tolerance and power-of-two max_slices 4..512')
  const active = transition_nm.filter(positive).length
  check((layers.length+active*max_slices)*wavelengths_nm.length<=131072,
    'Reduce the requested spectral or transition grid budget')
  const sharp = geometry(layers,transition_nm.map(() => 0),profile,1)
  const data = wavelengths_nm.map(wavelength_nm => {
    const indices = layers.map(l => indexAt(l.n,wavelength_nm))
    const nominal = response(stack,wavelength_nm,sharp.cells,indices)
    return {wavelength_nm,indices,nominal}
  })
  const history = []
  let previous,mesh,results,consecutive = 0
  for (let count=1; count<=max_slices; count*=2) {
    mesh = geometry(layers,transition_nm,profile,count)
    let worst = 0
    results = data.map(({wavelength_nm,indices,nominal},i) => {
      const actual = response(stack,wavelength_nm,mesh.cells,indices)
      const change = previous ? changes(actual,previous[i]) : null
      const error = Math.max(Math.abs(actual.balance_error),Math.abs(actual.loss_partition_error),
        ...(change ? Object.values(change) : []))
      check(Number.isFinite(error),'Nonfinite refinement diagnostics')
      worst = Math.max(worst,error)
      const delta = Object.fromEntries(powers.map(k => [k,actual[k]-nominal[k]]))
      return {wavelength_nm,indices,nominal,delta,change,...actual}
    })
    history.push({slices:count,cells:mesh.cells.length,worst:previous || !active ? worst : null})
    consecutive = worst<=tolerance && (previous || !active) ? consecutive+1 : 0
    if (!active || consecutive>=2) break
    previous = results
  }
  const within = active ? consecutive>=2 : consecutive===1
  return {status:within ? 'within_limits' : 'unresolved',profile,tolerance,history,
    sources:layers.map(l => l.n?.source??null),geometry:mesh,results,
    model:'isotropic local permittivity mixture',diffuse_scatter:null}
}
