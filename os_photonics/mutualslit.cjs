'use strict'
const plate=require('./backside.cjs')
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const cross=([a,b],[c,d])=>[a*c+b*d,b*c-a*d]
const add=([a,b],[c,d])=>[a+c,b+d]
const scale=([a,b],x)=>[a*x,b*x]
const div=(a,b)=>scale(cross(a,b),1/(b[0]**2+b[1]**2))
const minus=z=>[1-z[0],-z[1]]

// A common phase variable for all directions. Keep the actual plate
// phase even at mu=0 because returns of equal order remain coherent.
module.exports.ray=function(stack,angle_deg,r,p,ai,ae){
  const mu=stack.coherence
  const {g,coefficient,prompt}=plate.reflection({...stack,angle_deg,coherence:1})
  if(!(1-Math.hypot(...g)>1e-10))throw Error("Unresolved angular feedback")
  const denominator=minus(scale(g,mu))
  const first=mul(r.t,minus(g))
  const t=scale(div(first,denominator),ae/ai)
  const v=div(coefficient,denominator)
  return {g,p,A:plate({...stack,angle_deg}).A,R:{a:add(prompt,scale(v,mu)),b:v,y:ai},T:{a:t,b:mul(t,g),y:ae}}
}

module.exports.integrate=function(rows,mu,dk,slit,xr,xt,norm){
  const factor=(1-mu)*(1+mu)
  const width=slit&&slit[1]-slit[0],center=slit&&(slit[1]/2+slit[0]/2)
  const out={}
  for(const key of ['R','T']){
    const x=key==='R'?xr:xt
    let total=0,matched=0,passed=0
    for(let i=0;i<rows.length;i++)for(let j=0;j<=i;j++){
      const u=rows[i],v=rows[j],a=u[key],b=v[key]
      const denom=minus(cross(u.g,v.g))
      const [re,im]=add(cross(a.a,b.a),scale(div(cross(a.b,b.b),denom),factor))
      const d=(i-j)*dk
      const project=t=>re*Math.cos(t)-im*Math.sin(t)
      if(i===j)total+=u.p*re
      matched+=(i===j?1:2)*u.p*v.p*project(d*x)
      if(slit){
        const z=d*width/2,weight=i===j?1:a.y/b.y+b.y/a.y
        passed+=Math.sqrt(u.p*v.p)*weight*(z?Math.sin(z)/z:1)*project(d*center)
      }
    }
    out[key]=total/norm
    out['matched_'+key]=matched/(norm*norm)
    if(slit)out['slit_'+key]=passed*dk*width/(2*Math.PI*norm)
  }
  out.A=rows.reduce((s,r)=>s+r.p*r.A,0)/norm
  return out
}
