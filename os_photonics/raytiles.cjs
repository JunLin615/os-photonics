'use strict'
const check=ok=>{if(!ok)throw new RangeError('Invalid or overlapping registration tiles')}
const pair=v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite)
const overlap=([l,h],[a,b])=>Math.max(0,Math.min(h,b)-Math.max(l,a))

// Each incoming (site,ray) parcel has uniform conditional power density
// on its tile. Shift the parcel, not the coating boundaries.
module.exports=function tiles({size_mm,shift_mm,source},points,M) {
  check(typeof source==='string'&&source.trim()&&Array.isArray(size_mm)&&
    size_mm.length===points.length&&size_mm.every(p=>pair(p)&&p.every(x=>x>0))&&
    Array.isArray(shift_mm)&&shift_mm.length===M[0].length&&shift_mm.every(pair))
  const rect=points.map(({x_mm,y_mm},i)=>[x_mm,y_mm].map((v,k)=>{
    const a=size_mm[i][k]/2
    check(Number.isFinite(v-a)&&Number.isFinite(v+a)&&v+a>v-a)
    return [v-a,v+a]
  }))
  const area=(r,t)=>overlap(r[0],t[0])*overlap(r[1],t[1])
  rect.forEach((r,i)=>{
    check(Number.isFinite(area(r,r))&&area(r,r)>0)
    for(let j=0;j<i;j++) check(area(r,rect[j])===0)
  })
  const outside=M.map(row=>row.map(()=>0))
  const response=rect.map((r,i)=>shift_mm.map((offset,j)=>{
    const moved=r.map((axis,k)=>axis.map(v=>v+offset[k]))
    check(Math.abs(area(moved,moved)/area(r,r)-1)<1e-11)
    let covered=0,value=0
    rect.forEach((t,k)=>{
      const fraction=area(moved,t)/area(r,r)
      covered+=fraction
      value+=fraction*M[k][j]
    })
    check(Math.abs(covered)<=1+1e-11)
    outside[i][j]=Math.max(0,1-covered)
    return value
  }))
  return {source,response,outside,local_response:M}
}
