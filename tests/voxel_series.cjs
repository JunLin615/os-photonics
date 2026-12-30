const assert=require('node:assert/strict')
const run=require('../os_photonics/voxeliter.cjs')
const sphere={radius_nm:87,diameter_cells:4,n:1}
const config={wavelength_nm:532,sphere,rtol:1e-14}
const slopes=run(config).moments.map(({ijk})=>({ijk,dn:[.7,.1]}))
const index_series={order:4,slopes}
const empty=run({...config,index_series})
assert.equal(empty.index_series.status,'converged')
empty.moments.forEach(({material_field,material_volume_nm3},i)=>{
  const [a,b]=material_field[0]
  const [x,y]=empty.index_series.terms[0].moment_nm3[i][0]
  assert.ok(Math.abs(x-(.7*a-.1*b)*material_volume_nm3/(2*Math.PI))<1e-10)
  assert.ok(Math.abs(y-(.7*b+.1*a)*material_volume_nm3/(2*Math.PI))<1e-10)
})
for(const {ijk,dn} of slopes)dn[0]=.2*(ijk[0]-ijk[2])
function sample(d,series){
  const site_indices=slopes.map(({ijk,dn})=>({ijk,n:[1.42+.02*ijk[1]+d*dn[0],.02+d*dn[1]]}))
  return run({...config,sphere:{...sphere,site_indices},index_series:series})
}
const base=sample(0,index_series)
const h=1e-5,plus=sample(h),minus=sample(-h),full=sample(.01)
assert.equal(base.index_series.status,'converged')
base.moments.forEach((site,i)=>{
  for(const key of ['material_field','moment_nm3']){
    for(let j=0;j<3;j++)for(let c=0;c<2;c++){
      const value=r=>r.moments[i][key][j][c]
      const terms=base.index_series.terms.map(t=>t[key][i][j][c])
      const scale=key==='material_field'?1:site.material_volume_nm3
      assert.ok(Math.abs((value(plus)-value(minus))/(2*h)-terms[0])<scale*1e-8)
      const predicted=value(base)+terms.reduce((a,v,k)=>a+v*.01**(k+1),0)
      assert.ok(Math.abs(value(full)-predicted)<scale*1e-9)
    }
  }
})
assert.throws(()=>sample(0,{order:1,slopes:slopes.slice(1)}))
