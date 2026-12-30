'use strict'
const map=require('./raytiles.cjs')
const condition=require('./raycondition.cjs')

// With a common horizontal translation, monitor power for a fixed
// assignment is piecewise linear. All changes of slope are edge contacts.
module.exports=function offset(monitor,M,C,base,solve,points) {
  const {tiles}=monitor
  const {offset_x_mm:x,size_mm,shift_mm}=tiles
  if(!Array.isArray(x)||x.length!==2||!x.every(Number.isFinite)||x[0]>x[1]||
    monitor.max_tv!==undefined) throw Error('Expected one common offset interval without TV drift')
  map(tiles,points,M)
  const knots=new Set(x)
  const edges=points.map(({x_mm:c},i)=>[c-size_mm[i][0]/2,c+size_mm[i][0]/2]).flat()
  for(const from of edges) for(const to of edges) for(const [dx] of shift_mm) {
    const d=to-from-dx
    if(d>x[0]&&d<x[1]) knots.add(d)
  }
  const offsets=Array.from(knots).sort((a,b)=>a-b)
  if(offsets.length>128||offsets.length*(M.length+M[0].length)**2>20000)
    throw Error('Reduce offset scan')
  const probes=offsets.map(d=>{
    const shifted=shift_mm.map(([dx,dy])=>[dx+d,dy])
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
      if(!best||sign*y<sign*best.y)best={flow,x,y,offset_x_mm:d}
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
      keep(free.flow,x,free.value,offsets[k-1]+t*(d-offsets[k-1]),free.dual)
    }
    return best
  }
  const minimum=extreme('minimum',1),maximum=extreme('maximum',-1)
  if(!minimum&&!maximum)return {...info,status:'incompatible'}
  if(!minimum||!maximum)return {...info,status:'unresolved'}
  return {...info,status:'bounded',minimum,maximum,target_range:[
    Math.max(base.range[0],minimum.bound-2e-9),Math.min(base.range[1],maximum.bound+2e-9)]}
}
