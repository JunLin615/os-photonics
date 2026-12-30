const assert=require('node:assert/strict')
const run=require('../os_photonics/voxeliter.cjs')
const sphere={radius_nm:92,diameter_cells:4,n:1}
const config={wavelength_nm:532,sphere,rtol:1e-13}
const sites=run(config).moments
const rows=sites.map(({ijk},i)=>({ijk,gradient:[[1,.02*i],[0,1],[-.2,.5]]}))
const slopes=sites.map(({ijk},i)=>({ijk,dn:[Math.sin(i),Math.cos(i)]}))
for(const n of [1,[1.45,.01]]){
  const args={...config,sphere:{...sphere,n},index_series:{order:1,slopes}}
  const out=run({...args,index_gradient:[...rows].reverse()})
  const p=out.index_series.terms[0].moment_nm3
  const expected=4*Math.PI*p.reduce((s,v,i)=>s+v.reduce((a,z,j)=>
    a+z[0]*rows[i].gradient[j][0]+z[1]*rows[i].gradient[j][1],0),0)
  assert.equal(out.index_gradient.status,'converged')
  const derivative=out.index_gradient.sites.reduce((a,v,i)=>
    a+v.d_real*slopes[i].dn[0]+v.d_imag*slopes[i].dn[1],0)
  assert.ok(Math.abs(expected-derivative)<1e-9*Math.abs(expected))
}
assert.throws(()=>run({...config,index_gradient:rows.slice(1)}))
assert.throws(()=>run({...config,index_gradient:rows.map(()=>rows[0])}))
