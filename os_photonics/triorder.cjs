"use strict"
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]]
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]
const turn=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
function separated(t,u){
  return t.some((a,i)=>u.every(x=>turn(a,t[(i+1)%3],x)<=1e-15))
}
function triangle(points,ids){
  const v=ids.map(i=>points[i])
  const twice=turn(...v)
  if(!(twice>1e-9))throw Error("Require CCW triangles with resolved area")
  const normal=v.map((a,i)=>{
    const [x,y]=sub(v[(i+1)%3],a)
    return [y,-x]
  })
  const grad=normal.map((_,i)=>normal[(i+1)%3].map(x=>-x/twice))
  function moments(q){
    const q2=dot(q,q)
    if(!q2)return Array.from({length:6},(_,i)=>[twice/(i<3?6:24),0])
    // Divergence theorem along q. Integrate the constant and the two
    // affine endpoint functions on each edge before dividing by i |q|².
    const X=[0,0,0],Y=[0,0,0]
    const boundary=[]
    let x=0,y=0
    for(let i=0;i<3;i++){
      const j=(i+1)%3,a=dot(q,v[i]),b=dot(q,v[j]),d=(b-a)/2
      const s=d?Math.sin(d)/d:1
      const odd=Math.abs(d)<.01?d*(1/3-d*d*(1/30-d*d/840)):(s-Math.cos(d))/d
      const w=dot(normal[i],q)
      const c=w*Math.cos((a+b)/2),t=w*Math.sin((a+b)/2)
      // The product of the two endpoint weights is (1-u²)/4.
      const w2=d===0?1/6:odd/(2*d)
      boundary.push([c*w2,t*w2])
      x+=c*s;y+=t*s
      X[i]+=(c*s+t*odd)/2;Y[i]+=(t*s-c*odd)/2
      X[j]+=(c*s-t*odd)/2;Y[j]+=(t*s+c*odd)/2
    }
    const first=grad.map((g,i)=>{
      const f=dot(g,q)/q2
      return [(Y[i]+x*f)/q2,(-X[i]+y*f)/q2]
    })
    const mixed=boundary.map(([a,b],i)=>{
      const j=(i+1)%3,r=dot(grad[i],q),s=dot(grad[j],q)
      return [(b-r*first[j][1]-s*first[i][1])/q2,
        (-a+r*first[j][0]+s*first[i][0])/q2]
    })
    return [...first,...mixed]
  }
  return {v,ids,area:twice/2,moments}
}
module.exports=({vertices,triangles})=>{
  if(!Array.isArray(vertices)||!vertices.length||vertices.length>384||
    !vertices.every(p=>Array.isArray(p)&&p.length===2&&p.every(x=>Number.isFinite(x)&&x>=0&&x<=1))||
    !Array.isArray(triangles)||!triangles.length||triangles.length>128||
    !triangles.every(t=>Array.isArray(t)&&t.length===3&&t.every(i=>Number.isInteger(i)&&i>=0&&i<vertices.length)))
    throw Error("Require a mesh within one normalized period")
  const faces=triangles.map(t=>triangle(vertices,t))
  faces.forEach((t,i)=>{
    for(let j=0;j<i;j++){
      const u=faces[j]
      if(!separated(t.v,u.v)&&!separated(u.v,t.v))throw Error("Overlapping receiver triangles")
    }
  })
  const cache=new Map()
  function apply(k,l,z,row,edges){
    const key=k+","+l
    if(!cache.has(key)){
      if((cache.size+1)*faces.length>125000)throw Error("Reduce receiver or order count")
      const q=[2*Math.PI*k,2*Math.PI*l]
      cache.set(key,faces.map(t=>t.moments(q)))
    }
    cache.get(key).forEach((values,i)=>values.forEach(([x,y],j)=>{
      const value=x*z[0]-y*z[1]
      if(j<3)row[faces[i].ids[j]]+=value
      else edges[3*i+j-3]+=value
    }))
  }
  return {apply,vertices,edge_ids:faces.flatMap(t=>t.ids.map((k,i)=>[k,t.ids[(i+1)%3]])),triangles:triangles.map(([a,b,c])=>[a,c,b]),
    area:faces.reduce((s,t)=>s+t.area,0)}
}