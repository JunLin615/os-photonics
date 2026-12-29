"use strict"
// Bench coordinates in units of one source pitch, origin at cube center.
const sub=(a,b)=>a.map((v,i)=>v-b[i])
const cross=([x,y,z],[a,b,c])=>[y*c-z*b,z*a-x*c,x*b-y*a]
const dot=(x,y)=>x[0]*y[0]+x[1]*y[1]+x[2]*y[2]
const mean=points=>[0,1,2].map(j=>points.reduce((s,p)=>s+p[j],0)/points.length)

function clip(faces,j,value,sign){
  const section=[],next=[]
  for(const face of faces){
    const out=[]
    let a=face.at(-1),da=sign*(a[j]-value)
    for(const b of face){
      const db=sign*(b[j]-value)
      if((da<0)!==(db<0)){
        const t=da/(da-db)
        const point=a.map((x,k)=>k===j?value:x+t*(b[k]-x))
        out.push(point)
        if(!section.some(p=>Math.hypot(...sub(point,p))<1e-14))section.push(point)
      }
      if(db>=0)out.push(b)
      a=b;da=db
    }
    if(out.length>=3)next.push(out)
  }
  if(section.length>=3){
    const center=mean(section),x=(j+1)%3,y=(j+2)%3
    const angle=p=>Math.atan2(p[y]-center[y],p[x]-center[x])
    next.push(section.sort((a,b)=>angle(a)-angle(b)))
  }
  return next
}

module.exports=function orientedBox(axes){
  const vertices=Array.from({length:8},(_,i)=>[0,1,2].map(j=>
    axes.reduce((s,a,k)=>s+((i&(1<<k)) ? .5 : -.5)*a[j],0)))
  const extent=[0,1,2].map(j=>Math.max(...vertices.map(v=>v[j])))
  const cube=[[0,1,3,2],[4,5,7,6],[0,2,6,4],[1,3,7,5],[0,1,5,4],[2,3,7,6]]
    .map(f=>f.map(i=>vertices[i]))
  function intersect(bounds){
    let faces=cube
    for(let j=0;j<3;j++){
      const [lo,hi]=bounds[j]
      if(lo>=extent[j]||hi<=-extent[j])return null
      if(lo>-extent[j])faces=clip(faces,j,lo,1)
      if(hi<extent[j])faces=clip(faces,j,hi,-1)
      if(!faces.length)return null
    }
    // Any convex combination is inside, so face orientation is immaterial.
    const origin=mean(faces.flat())
    let total=0
    const first=[0,0,0]
    for(const face of faces){
      const a=sub(face[0],origin)
      for(let i=2;i<face.length;i++){
        const b=sub(face[i-1],origin),c=sub(face[i],origin)
        const mass=Math.abs(dot(a,cross(b,c)))/6
        total+=mass
        for(let j=0;j<3;j++)first[j]+=mass*(origin[j]+(a[j]+b[j]+c[j])/4)
      }
    }
    return total>0?{fraction:total,center:first.map(v=>v/total)}:null
  }
  return {extent,intersect}
}
