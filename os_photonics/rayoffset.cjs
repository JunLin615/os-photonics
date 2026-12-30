'use strict'
const map=require('./raytiles.cjs')
const condition=require('./raycondition.cjs')

// For a fixed assignment the monitor is bilinear between edge contacts.
// A serpentine path through all grid vertices thus visits both extrema
// and attains every intermediate reading, with linear interpolation.
function knots(bounds,sizes,shifts,centers) {
  if(!Array.isArray(bounds)||bounds.length!==2||!bounds.every(Number.isFinite)||bounds[0]>bounds[1])
    throw Error('Invalid common offset interval')
  const values=new Set(bounds)
  const edges=centers.map((c,i)=>[c-sizes[i]/2,c+sizes[i]/2]).flat()
  for(const from of edges) for(const to of edges) for(const shift of shifts) {
    const d=to-from-shift
    if(d>bounds[0]&&d<bounds[1]) values.add(d)
  }
  return Array.from(values).sort((a,b)=>a-b)
}
module.exports=function offset(monitor,M,C,base,solve,points) {
  const {tiles,max_tv}=monitor
  const {offset_x_mm:x=[0,0],offset_y_mm:y=[0,0],size_mm,shift_mm}=tiles
  if(max_tv!==undefined)throw Error('Offset intervals do not include TV drift')
  map(tiles,points,M)
  const axis=(bounds,k,key)=>knots(bounds,size_mm.map(v=>v[k]),shift_mm.map(v=>v[k]),
    points.map(p=>p[key]))
  const xs=axis(x,0,'x_mm'),ys=axis(y,1,'y_mm')
  const count=xs.length*ys.length
  if(count>128||count*(M.length+M[0].length)**2>20000)throw Error('Reduce offset scan')
  const offsets=ys.flatMap((v,i)=>(i%2?xs.slice().reverse():xs).map(u=>[u,v]))
  const probes=offsets.map(([u,v])=>{
    const shifted=shift_mm.map(([dx,dy])=>[dx+u,dy+v])
    return map({...tiles,shift_mm:shifted},points,M).response
  })
  const cuts=probes.map(B=>condition(monitor,B,C,base,solve))
  const info={source:tiles.source,offsets_mm:offsets,knot_status:cuts.map(r=>r.status)}
  if(cuts.some(r=>r.status==='unresolved'))return {...info,status:'unresolved'}
  const [low,high]=monitor.range
  function extreme(key,sign) {
    let best=null
    const free=base[key]
    function keep(flow,x,y,d,bound) {
      const outer=best?sign*Math.min(sign*best.bound,sign*bound):bound
      if(!best||sign*y<sign*best.y)best={flow,x,y,offset_x_mm:d[0],offset_y_mm:d[1]}
      best.bound=outer
    }
    const readings=probes.map(B=>B.reduce((total,row,i)=>total+
      row.reduce((s,v,j)=>s+v*free.flow[i][j],0),0))
    for(let k=0;k<cuts.length;k++) {
      const cut=cuts[k],d=offsets[k]
      if(cut.status==='bounded') {
        const {flow,x,y,dual}=cut[key]
        keep(flow,x,y,d,dual)
      }
      if(!k)continue
      const a=readings[k-1],b=readings[k]
      if(Math.min(a,b)>high||Math.max(a,b)<low||a===b)continue
      const x=Math.min(high,Math.max(low,a)),t=(x-a)/(b-a)
      keep(free.flow,x,free.value,offsets[k-1].map((v,i)=>v+t*(d[i]-v)),free.dual)
    }
    return best
  }
  const minimum=extreme('minimum',1),maximum=extreme('maximum',-1)
  if(!minimum&&!maximum)return {...info,status:'incompatible'}
  if(!minimum||!maximum)return {...info,status:'unresolved'}
  return {...info,status:'bounded',minimum,maximum,target_range:[
    Math.max(base.range[0],minimum.bound-2e-9),Math.min(base.range[1],maximum.bound+2e-9)]}
}
