"use strict"

// Clip CCW polygons in normalized pupil coordinates before integrating
// each intensity harmonic. Equality includes a flat face at the limit.
function clip(face,vertices,T,L){
  const polygon=[]
  face.forEach((i,k)=>{
    const j=face[(k+1)%3],a=vertices[i],b=vertices[j]
    if(T[i]>=L)polygon.push(a)
    if(T[i]<L&&T[j]>L||T[i]>L&&T[j]<L){
      const s=(L-T[i])/(T[j]-T[i])
      if(!(s>0&&s<1))throw Error("Unresolved temperature crossing")
      polygon.push(a.map((v,d)=>v+s*(b[d]-v)))
    }
  })
  return polygon.length>=3?polygon:[]
}
function region({triangles,vertices},T,L){
  let area=0,power=0
  const edges=[]
  for(const face of triangles){
    const p=clip(face,vertices,T,L)
    p.forEach(([u,v],i)=>{
      const [x,y]=p[(i+1)%p.length]
      const dx=x-u,dy=y-v
      area+=((u-p[0][0])*dy-(v-p[0][1])*dx)/2
      edges.push([u+dx/2,v+dy/2,dx,dy])
    })
  }
  const cache=new Map()
  function apply(k,l,[re,im],scale){
    if(!k&&!l){power+=area*re*scale;return}
    const key=k+","+l
    if(!cache.has(key)){
      let a=0,b=0
      for(const [u,v,dx,dy] of edges){
        const phi=2*Math.PI*(k*u+l*v),d=Math.PI*(k*dx+l*dy)
        const w=(k*dy-l*dx)*(d?Math.sin(d)/d:1)/(2*Math.PI*(k*k+l*l))
        a+=w*Math.sin(phi)
        b-=w*Math.cos(phi)
      }
      cache.set(key,[a,b])
    }
    const [x,y]=cache.get(key)
    power+=(re*x-im*y)*scale
  }
  return {apply,result:()=>({area,power_W:power})}
}
module.exports=(mesh,{temperature_K,limit_K,error_K=0,source})=>{
  if(!mesh||!Array.isArray(temperature_K)||temperature_K.length!==mesh.vertices.length||
     !Number.isFinite(error_K)||error_K<0||!Number.isFinite(limit_K)||limit_K<=0||
     !temperature_K.every(t=>Number.isFinite(t)&&t>error_K&&Number.isFinite(t+error_K))||
     typeof source!=="string"||!source.trim())throw Error("Expected receiver, sourced nodal temperatures, limit and absolute error in K")
  const regions=[-1,0,1].map(s=>region(mesh,temperature_K.map(t=>t+s*error_K),limit_K))
  return {
    apply(...args){for(const r of regions)r.apply(...args)},
    result(mapped,tol){
      const [lower,nominal,upper]=regions.map(r=>r.result())
      if(!(lower.power_W>=-tol&&lower.power_W<=nominal.power_W+tol&&
        nominal.power_W<=upper.power_W+tol&&upper.power_W<=mapped+tol))
        throw Error("Unresolved hot power")
      return {source,limit_K,error_K,lower,nominal,upper}
    }
  }
}
