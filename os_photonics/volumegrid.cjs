'use strict'

const voxelheat = require('./voxelheat.cjs')
const vector = a=>Array.isArray(a) && a.length===3 && a.every(Number.isFinite)
const product = a=>a[0]*a[1]*a[2]
function check(ok,message) { if (!ok) throw new RangeError(message) }

module.exports = function volumegrid({optical,grid,max_cells=100000,weights=false}) {
  const {frame,origin_m,shape,spacing_m} = grid
  check(frame==='bench' && vector(origin_m) && vector(shape) &&
    shape.every(n=>Number.isSafeInteger(n) && n>0) &&
    vector(spacing_m) && spacing_m.every(h=>h>0) &&
    Number.isSafeInteger(max_cells) && max_cells>0 && product(shape)<=max_cells &&
    product(shape)<=4294967295,'Invalid bench grid or cell budget exceeded')
  check(typeof weights==="boolean","Expected boolean weights")
  const V = product(spacing_m)
  check(Number.isFinite(V) && V>0,'Unresolved receiver volume')
  check(optical && optical.sheet_z_m===undefined,'Use a volume without sheet projection')
  const result = voxelheat(optical)
  const {volume,diagnostics,optical:solver} = result
  if (result.status!=='volume_only')
    return {status:result.status,solver,diagnostics,grid:null}
  const {source,points_m,power_W,total_W,edges_m,cell_volume_m3,centroid_m} = volume
  check(edges_m.every(e=>e.filter(x=>x!==0).length===1),
    'Only axis-aligned cubic source cells are supported')
  const side = Math.hypot(...edges_m[0])
  const watts = Array(product(shape)).fill(0), uncovered = []
  const transfer = weights ? points_m.map(()=>[]) : null
  const moment = [0,0,0]
  function overlaps(center,j) {
    const h = spacing_m[j], p = center-origin_m[j]
    const lo = p-side/2, hi = p+side/2
    check(Number.isFinite(hi) && hi>lo,'Unresolved source coordinates')
    const list = []
    for (let i=Math.max(0,Math.floor(lo/h));i<Math.min(shape[j],Math.ceil(hi/h));i++) {
      const width = Math.min(hi,(i+1)*h)-Math.max(lo,i*h)
      if (width>0) list.push([i,width])
    }
    return list
  }
  for (let s=0;s<points_m.length;s++) {
    const [xs,ys,zs] = points_m[s].map(overlaps)
    let fraction = 0
    for (const [z,dz] of zs) for (const [y,dy] of ys) for (const [x,dx] of xs) {
      const f = dx*dy*dz/cell_volume_m3, p = f*power_W[s]
      fraction += f
      const index = x+shape[0]*(y+shape[1]*z)
      watts[index] += p
      if (weights) transfer[s].push([index,f])
      const ijk = [x,y,z]
      for (let j=0;j<3;j++) moment[j] += (ijk[j]+0.5)*spacing_m[j]*p
    }
    check(Number.isFinite(fraction) && fraction<=1+1e-10,'Inconsistent overlap')
    if (fraction<1-1e-10) uncovered.push({index:s,fraction,unmapped_W:power_W[s]*(1-fraction)})
  }
  const mapped_W = watts.reduce((a,b)=>a+b,0)
  const unmapped_W = uncovered.reduce((s,r)=>s+r.unmapped_W,0)
  const balance_error_W = mapped_W+unmapped_W-total_W
  check(Math.abs(balance_error_W)<=1e-10*total_W,'Inconsistent volume power')
  const mapped_centroid_m = mapped_W>0 ? moment.map((p,i)=>origin_m[i]+p/mapped_W) : null
  const shift_m = mapped_centroid_m && mapped_centroid_m.map((v,i)=>v-centroid_m[i])
  return {status:uncovered.length?'incomplete':'mapped',source,solver,diagnostics,
    total_W,mapped_W,unmapped_W,balance_error_W,uncovered,centroid_m,mapped_centroid_m,shift_m,
    ...(weights && !uncovered.length ? {transfer,source_power_W:power_W} : {}),
    grid:uncovered.length ? null : {frame,origin_m,shape,spacing_m,generation_W_m3:watts.map(p=>p/V)}}
}
