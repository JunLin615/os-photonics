"use strict"
// Clip a convex polygon by dist <= 0, preserving points on the boundary.
module.exports=function clip(vertices,dist){
  const next=[]
  for(let i=0;i<vertices.length;i++){
    const from=vertices[i],to=vertices[(i+1)%vertices.length]
    const l=dist(from),r=dist(to)
    if(!Number.isFinite(l-r))throw Error("Invalid clipping distances")
    if(l<=0)next.push(from)
    if((l<0&&r>0)||(l>0&&r<0)){
      const f=l/(l-r)
      next.push(from.map((z,j)=>(1-f)*z+f*to[j]))
    }
  }
  return next
}
