"use strict"
// Common affine registration. Polygon coordinates are gain minus one
// and offset at the pivot. Each path is affine inside an order cell.
module.exports=function axis(spec,knots,dist,target){
  const {source,pivot_nm:p,gain,offset_nm:d,anchors=[]}=spec??{}
  const pair=a=>Array.isArray(a)&&a.length===2&&a.every(Number.isFinite)&&a[0]<=a[1]
  if(typeof source!=="string"||!source.trim()||!Number.isFinite(p)||p<=0||
    !pair(gain)||gain[0]<=0||!pair(d)||!Array.isArray(anchors)||anchors.length>16||
    knots.length>20)throw Error("Expected sourced affine wavelength calibration with at most 20 knots")
  const [a,b]=gain.map(g=>g-1),[l,h]=d
  const shift=(x,y,w)=>w+(w-p)*x+y
  let poly=[[a,l],[b,l],[b,h],[a,h]]
  if(poly.some(([x,y])=>!(shift(x,y,knots[0])>0&&Number.isFinite(shift(x,y,knots.at(-1))))))
    throw Error("Invalid wavelength scale")
  function clip(vertices,f){
    const result=[]
    let prev=vertices.at(-1)
    if(!prev)return result
    let u=f(...prev)
    for(const v of vertices){
      const w=f(...v)
      if((u<0&&w>0)||(u>0&&w<0)){
        const t=u/(u-w)
        result.push(prev.map((z,j)=>z+(v[j]-z)*t))
      }
      if(w>=0)result.push(v)
      prev=v;u=w
    }
    if(result.length>512)throw Error("Unresolved polygon")
    return result
  }
  let anchor_guard_nm=0
  for(const {indicated_nm:w,physical_nm:r} of anchors){
    if(!Number.isFinite(w)||w<=0||!pair(r)||r[0]<=0)throw Error("Invalid anchor")
    // Outward slack on both faces preserves a zero-width strip when
    // its first interpolated intersection rounds to the wrong side.
    const pad=128*Number.EPSILON*Math.max(Math.abs(w-r[0]),Math.abs(w-r[1]),
      Math.abs((w-p)*a),Math.abs((w-p)*b),Math.abs(l),Math.abs(h),1)
    anchor_guard_nm=Math.max(anchor_guard_nm,pad)
    poly=clip(poly,(x,y)=>(w-r[0])+(w-p)*x+y+pad)
    poly=clip(poly,(x,y)=>(r[1]-w)-(w-p)*x-y+pad)
    if(!poly.length)throw Error("Inconsistent wavelength anchors or numerical precision")
  }
  let cells=[poly]
  for(const t of target)for(const w of knots){
    const f=(x,y)=>(w-t)+(w-p)*x+y
    cells=cells.flatMap(v=>{
      const z=v.map(u=>f(...u))
      if(Math.min(...z)>=0||Math.max(...z)<=0)return [v]
      return [clip(v,f),clip(v,(x,y)=>-f(x,y))]
    })
    if(cells.length>1200)throw Error("Unresolved wavelength ordering")
  }
  const width=target[1]-target[0]
  function maxPath(s,t){
    let lower=Math.min(0,t-s),upper=lower,witness=poly[0]
    for(const v of cells){
      const x=v.reduce((z,u)=>z+u[0]/v.length,0)
      const y=v.reduce((z,u)=>z+u[1]/v.length,0)
      const costs=[]
      for(const [i,w] of knots.entries())for(const [j,z] of knots.entries()){
        const left=w-s+(w-p)*x+y>0,right=t-z-(z-p)*x-y>0
        const c=dist[i][j]
        costs.push([c+(left?w-s:0)+(right?t-z:0),
          c+(left?w-p:0)+(right?p-z:0),Number(left)-Number(right)])
      }
      let lo=lower,hi=Math.max(0,t-s)
      for(let step=0;step<44;step++){
        const level=(lo+hi)/2
        let feasible=v
        for(const [c,m,n] of costs){
          feasible=clip(feasible,(x,y)=>c-level+m*x+n*y)
          if(!feasible.length)break
        }
        if(feasible.length){lo=level;witness=feasible[0]}else hi=level
      }
      lower=lo
      upper=Math.max(upper,hi)
    }
    return {lower,upper,gain:1+witness[0],offset_nm:witness[1]}
  }
  const hi=maxPath(...target),lo=maxPath(target[1],target[0])
  return {source,anchor_guard_nm,cells:cells.length,mean_T:[-lo.upper/width,hi.upper/width],
    low:{gain:lo.gain,offset_nm:lo.offset_nm,witness_T:-lo.lower/width},
    high:{gain:hi.gain,offset_nm:hi.offset_nm,witness_T:hi.lower/width}}
}
