'use strict'
const assert=require('node:assert/strict')
const solve=require('../os_photonics/voxeliter.cjs')

const sphere={radius_nm:142.08,n:[1.5,.01],diameter_cells:6,match_sixth:true,
  linear_correction:true,radial_correction:true,harmonic_correction:true,cubic_correction:true}
const args={sphere,wavelength_nm:532,rtol:1e-12,pair_cache_bytes:1048576}
const uniform=solve(args)
assert.equal(uniform.status,'converged')
sphere.site_indices=uniform.moments.map(({ijk})=>({ijk,n:sphere.n})).reverse()
assert.deepEqual(solve(args),uniform)

// Lorentz reciprocity with two non-collinear excitations, no conjugation.
for(const site of sphere.site_indices) {
  const [i,j,k]=site.ijk
  site.n=[1.4+.02*i+.005*j*k,.001+.002*j]
}
function response(axis,component,otherAxis,otherComponent) {
  const direction=[0,0,0],polarization=[0,0,0]
  direction[axis]=polarization[component]=1
  const result=solve({...args,direction,polarization})
  assert.equal(result.status,'converged')
  assert.ok(Math.abs(result.balance_error_nm2)<1e-5)
  const sum=[0,0]
  for(const {center_nm,moment_nm3} of result.moments) {
    const t=center_nm[otherAxis]*2*Math.PI/args.wavelength_nm
    const [re,im]=moment_nm3[otherComponent]
    sum[0]+=re*Math.cos(t)-im*Math.sin(t)
    sum[1]+=im*Math.cos(t)+re*Math.sin(t)
  }
  return sum
}
const a=response(2,0,1,0),b=response(1,0,2,0)
assert.ok(Math.hypot(...a)>1)
assert.ok(Math.hypot(a[0]-b[0],a[1]-b[1])<1e-10*Math.hypot(...a))
