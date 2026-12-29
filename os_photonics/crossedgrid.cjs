'use strict'

// Periodic x,y and bounded z. Coordinates here are relative to the
// stack, in nm, to avoid subtracting nearly equal bench positions.
function check(ok,message) {
  if (!ok) throw new RangeError(message)
}
const sum=a=>a.reduce((x,y)=>x+y,0)
const product=a=>a.reduce((x,y)=>x*y,1)
function overlaps(n,m,offset,span,wrap) {
  // Work in destination cell units. Carry the unwrapped index until
  // the exact overlap and local displacement have both been computed.
  const pitch=span*m/n, start=offset*m
  return Array.from({length:n},(_,i)=>{
    const lo=start+i*pitch, hi=start+(i+1)*pitch
    const pieces=[]
    for (let j=Math.floor(lo);j<Math.ceil(hi);j++) {
      if (!wrap && (j<0 || j>=m)) continue
      const a=Math.max(lo,j), b=Math.min(hi,j+1)
      if (b>a) pieces.push({index:(j%m+m)%m,fraction:(b-a)/pitch,
        shift:j+.5-(a+b)/2})
    }
    check(Math.abs(sum(pieces.map(t=>t.fraction))-1)<1e-10,'Unresolved periodic overlap')
    return pieces
  })
}

module.exports=function crossedgrid(fields,profiles,px,py,volume) {
  const {stack_shape:shape,corner_nm:corner=[-px/2,-py/2],origin_m:origin}=volume
  check(Array.isArray(shape) && shape.length===3 &&
    shape.every(n=>Number.isInteger(n)&&n>0) && product(shape)<=100000 &&
    Array.isArray(corner) && corner.length===2 && corner.every(Number.isFinite),
    'Specify a positive stack_shape up to 100000 cells and optional x,y corner_nm')
  const {layers,source,incident_cell_W}=fields
  const depth=layers.at(-1).bottom_nm
  const spacing_m=[px,py,depth].map((d,i)=>d*1e-9/shape[i])
  const origin_m=[...corner,0].map((v,i)=>origin[i]+v*1e-9)
  const V=product(spacing_m)
  check(V>0 && Number.isFinite(V) &&
    origin_m.every((x,i)=>Number.isFinite(x) && x+spacing_m[i]>x),'Unresolved common grid')
  const total_W=sum(layers.map(l=>l.heat.total_W))
  const failed=layers.flatMap((l,i)=>l.heat.grid?[]:[i])
  if (failed.length) return {source,status:'loss_unresolved',failed,total_W,grid:null}

  const [X,Y,Z]=shape
  const watts=Array(product(shape)).fill(0)
  let work=0
  const reports=layers.map((l,i)=>{
    const {dx,dy}=profiles[i]
    const {grid,total_W}=l.heat
    const [nx,ny,nz]=grid.shape
    const offset=(a,b,p)=>((a%p-b%p)/p-.5)%1
    const xs=overlaps(nx,X,offset(dx,corner[0],px),1,true)
    const ys=overlaps(ny,Y,offset(dy,corner[1],py),1,true)
    const zs=overlaps(nz,Z,l.top_nm/depth,(l.bottom_nm-l.top_nm)/depth,false)
    work+=product([xs,ys,zs].map(axis=>sum(axis.map(p=>p.length))))
    check(work<=3000000,'Reduce common grid overlap budget')
    const cell=product(grid.spacing_m)
    const moment=[0,0,0]
    const z_power_W=Array(Z).fill(0)
    grid.generation_W_m3.forEach((density,k)=>{
      if (!density) return
      const plane=Math.floor(k/nx)
      for (const x of xs[k%nx]) for (const y of ys[plane%ny]) for (const z of zs[Math.floor(plane/ny)]) {
        const p=density*cell*x.fraction*y.fraction*z.fraction
        watts[x.index+X*(y.index+Y*z.index)]+=p
        z_power_W[z.index]+=p
        moment[0]+=p*x.shift
        moment[1]+=p*y.shift
        moment[2]+=p*z.shift
      }
    })
    const mapped_W=sum(z_power_W)
    const fraction=z_power_W.map((_,z)=>Math.max(0,
      Math.min(z+1,l.bottom_nm/depth*Z)-Math.max(z,l.top_nm/depth*Z)))
    const spill_W=sum(z_power_W.map((p,z)=>p*(1-Math.min(1,fraction[z]))))
    check(Math.abs(mapped_W-total_W)<=1e-10*total_W,'Layer registration lost power')
    return {total_W,mapped_W,balance_error_W:mapped_W-total_W,z_power_W,spill_W,
      shift_m:mapped_W?moment.map((x,j)=>x*spacing_m[j]/mapped_W):null}
  })
  const mapped_W=sum(watts), generation_W_m3=watts.map(p=>p/V)
  check(Math.abs(mapped_W-total_W)<=1e-10*total_W &&
    generation_W_m3.every(v=>Number.isFinite(v)&&v>=0),'Stack registration lost power')
  return {source,status:'mapped',layers:reports,total_W,mapped_W,balance_error_W:mapped_W-total_W,
    flux_error_W:mapped_W-fields.flux_A*incident_cell_W,spill_W:sum(reports.map(r=>r.spill_W)),
    grid:{frame:'bench',origin_m,shape,spacing_m,generation_W_m3}}
}
