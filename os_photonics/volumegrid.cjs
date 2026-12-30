'use strict'

const voxelheat = require('./voxelheat.cjs')
const vector = a=>Array.isArray(a) && a.length===3 && a.every(Number.isFinite)
const product = a=>a[0]*a[1]*a[2]
function check(ok,message) { if (!ok) throw new RangeError(message) }

// Volume of a unit ball cut by an axis-aligned box. All coordinates
// are relative to the sphere center and scaled by the physical radius.
function ballBox(lo,hi) {
  const a=lo.map(v=>Math.max(-1,v)), b=hi.map(v=>Math.min(1,v))
  if (a.some((v,i)=>v>=b[i])) return 0
  if (Math.hypot(...a.map((v,i)=>Math.max(v,-b[i],0)))>=1) return 0
  const full=product(b.map((v,i)=>v-a[i]))
  if (Math.hypot(...a.map((v,i)=>Math.max(-v,b[i])))<=1) return full

  // Area of a quadrant rectangle intersected with the disk on plane x.
  function face(x,y,z) {
    const R2=1-x*x, R=Math.sqrt(R2)
    if (!R) return 0
    if (y*y+z*z<=R2) return y*z
    const u=Math.min(y,R), v=Math.min(z,R)
    const du=Math.sqrt(Math.max(0,(R-u)*(R+u)))
    const dv=Math.sqrt(Math.max(0,(R-v)*(R+v)))
    return (u*du+v*dv+R2*(Math.atan2(u,du)-Math.atan2(dv,v)))/2
  }
  // Solid angle in one octant satisfying X>x and Y>y on the unit sphere.
  function pair(x,y) {
    const h2=1-x*x-y*y
    if (h2<=0) return 0
    const h=Math.sqrt(h2)
    return Math.atan2(h,x*y)-x*Math.atan2(h,y)-y*Math.atan2(h,x)
  }
  // Divergence theorem: three outer plane pieces plus spherical surface.
  // When the corner is outside the ball no triple cap overlap remains.
  function octant(x,y,z) {
    if (!x||!y||!z) return 0
    if (x*x+y*y+z*z<=1) return x*y*z
    const surface=Math.PI/2*(x+y+z-2)+pair(x,y)+pair(y,z)+pair(z,x)
    return (x*face(x,y,z)+y*face(y,z,x)+z*face(z,x,y)+surface)/3
  }
  let volume=0
  for (const x of [-a[0],b[0]]) for (const y of [-a[1],b[1]]) for (const z of [-a[2],b[2]])
    volume+=Math.sign(x*y*z)*octant(Math.abs(x),Math.abs(y),Math.abs(z))
  return Math.min(full,Math.max(0,volume))
}

module.exports = function volumegrid({optical,grid,max_cells=100000,weights=false,rotate=false}) {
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
  const sphere=volume.geometry==='sphere_parts'
  const basis=sphere?volume.axes_bench:edges_m
  const aligned=basis.every(e=>e.filter(x=>x!==0).length===1)
  check(typeof rotate==="boolean"&&(aligned||(!sphere&&rotate)),
    'Rotated full cubes require rotate=true, partial spheres must be aligned')
  const oriented=aligned?null:require("./orientedbox.cjs")(optical.axes_bench)
  let clips=0
  const side=sphere?null:Math.hypot(...edges_m[0])
  const receiver=sphere?Array(product(shape)).fill(0):null
  const radius=volume.radius_m
  const sourceVolumes=[]
  let geometryL1=0
  const watts = Array(product(shape)).fill(0), uncovered = []
  const transfer = weights ? points_m.map(()=>[]) : null
  const covered=[0,0,0],offset=[0,0,0]
  const moment = [0,0,0]
  function overlaps(center,j) {
    const h = spacing_m[j], p = center-origin_m[j]
    const half=side*(oriented?oriented.extent[j]:.5)
    const lo = p-half, hi = p+half
    check(Number.isFinite(hi) && hi>lo,'Unresolved source coordinates')
    const list = []
    for (let i=Math.max(0,Math.floor(lo/h));i<Math.min(shape[j],Math.ceil(hi/h));i++) {
      const width = Math.min(hi,(i+1)*h)-Math.max(lo,i*h)
      if (width>0) list.push([i,oriented?[(i*h-p)/side,((i+1)*h-p)/side]:width])
    }
    return list
  }
  // In sphere mode work entirely in unit-radius coordinates. Intersect
  // each optical cube with each candidate receiver before clipping to the ball.
  function sphereParts(s) {
    const d=volume.diameter_cells
    const lower=Array(3),upper=Array(3)
    for (let j=0;j<3;j++) {
      const axis=basis[j].findIndex(x=>x!==0)
      const v=volume.ijk[s][j]
      const t=basis[j][axis]>0?v:d-1-v
      lower[axis]=2*t/d-1
      upper[axis]=2*(t+1)/d-1
    }
    const source=ballBox(lower,upper)
    check(source>0,'Unresolved clipped volume')
    const physical=source*radius**3
    sourceVolumes.push(physical)
    geometryL1+=Math.abs(physical-volume.material_volume_m3[s])
    return lower.map((l,j)=>{
      const h=spacing_m[j]/radius, o=(origin_m[j]-volume.center_m[j])/radius
      check(Number.isFinite(h)&&Number.isFinite(o)&&o+h>o,'Unresolved sphere coordinates')
      const list=[]
      for (let i=Math.max(0,Math.floor((l-o)/h));i<Math.min(shape[j],Math.ceil((upper[j]-o)/h));i++) {
        const a=Math.max(l,o+i*h), b=Math.min(upper[j],o+(i+1)*h)
        if (a<b) list.push([i,[a,b]])
      }
      return list
    })
  }
  for (let s=0;s<points_m.length;s++) {
    const [xs,ys,zs] = sphere?sphereParts(s):points_m[s].map(overlaps)
    if(oriented){
      clips+=xs.length*ys.length*zs.length
      check(clips<=100000,"Reduce oriented cube overlap candidates")
    }
    let fraction = 0
    for (const [z,dz] of zs) for (const [y,dy] of ys) for (const [x,dx] of xs) {
      const piece=oriented?.intersect([dx,dy,dz])
      const overlap=oriented?cell_volume_m3*(piece?.fraction??0):sphere?ballBox([dx[0],dy[0],dz[0]],[dx[1],dy[1],dz[1]])*radius**3:dx*dy*dz
      if (!overlap) continue
      const f=overlap/(sphere?sourceVolumes[s]:cell_volume_m3), p=f*power_W[s]
      fraction += f
      const index = x+shape[0]*(y+shape[1]*z)
      watts[index] += p
      if (sphere) receiver[index]+=overlap
      if (weights) transfer[s].push([index,f])
      const ijk = [x,y,z]
      for (let j=0;j<3;j++){
        const i=ijk[j],h=spacing_m[j],target=(i+.5)*h
        moment[j]+=target*p
        if(!sphere){
          const u=points_m[s][j]-origin_m[j]
          const center=piece?u+side*piece.center[j]:
            (Math.max(u-side/2,i*h)+Math.min(u+side/2,(i+1)*h))/2
          covered[j]+=center*p
          offset[j]+=(target-center)*p
        }
      }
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
  const volumes={}
  if(!sphere){
    const c=mapped_W>0?covered.map((v,i)=>origin_m[i]+v/mapped_W):null
    volumes.covered_centroid_m=c
    volumes.clipping_shift_m=c&&c.map((v,i)=>v-centroid_m[i])
    volumes.cell_shift_m=c&&offset.map(v=>v/mapped_W)
  }
  if (sphere) {
    const source_volume_m3=sourceVolumes.reduce((s,v)=>s+v,0)
    const mapped_volume_m3=receiver.reduce((s,v)=>s+v,0)
    const unmapped_volume_m3=uncovered.reduce((s,u)=>s+(1-u.fraction)*sourceVolumes[u.index],0)
    const volume_balance_error_m3=mapped_volume_m3+unmapped_volume_m3-source_volume_m3
    const exact=4*Math.PI*radius**3/3
    check(Math.abs(source_volume_m3-exact)<=1e-10*exact&&
      Math.abs(volume_balance_error_m3)<=1e-10*exact,'Inconsistent sphere volume')
    Object.assign(volumes,{source_volume_m3,mapped_volume_m3,unmapped_volume_m3,
      volume_balance_error_m3,receiver_material_volume_m3:receiver,
      optical_volume_m3:volume.occupied_m3,geometry_l1_error_m3:geometryL1,
      optical_shift_m:volume.optical_shift_m})
  }
  return {...volumes,...(result.conversion?{conversion:result.conversion}:{}),status:uncovered.length?'incomplete':'mapped',source,solver,diagnostics,
    total_W,mapped_W,unmapped_W,balance_error_W,uncovered,centroid_m,mapped_centroid_m,shift_m,
    ...(weights && !uncovered.length ? {transfer,source_ijk:volume.ijk,source_power_W:power_W} : {}),
    grid:uncovered.length ? null : {frame,origin_m,shape,spacing_m,generation_W_m3:watts.map(p=>p/V)}}
}
