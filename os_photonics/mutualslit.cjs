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
  return {g,p,A:plate({...stack,angle_deg}).A,R:{a:add(prompt,scale(v,mu)),b:v,y:ai},T:{first:scale(first,ae/ai),a:t,b:mul(t,g),y:ae}}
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

// Group return pairs by their order difference. The equal-order
// correlation gives the constant, and each angular row contributes
// its own geometric tail for the positive differences.
module.exports.envelope=function(rows,dk,slit,norm,query){
  const width=slit[1]-slit[0],center=slit[1]/2+slit[0]/2
  const [lo,hi]=query.range
  let base=0,curvature=0
  const terms=rows.map((u,i)=>{
    let sum=[0,0]
    rows.forEach((v,j)=>{
      const d=(i-j)*dk,z=d*width/2
      const adm=.5*(u.T.y/v.T.y+v.T.y/u.T.y)
      const w=adm*Math.sqrt(u.p*v.p)*(z?Math.sin(z)/z:1)*dk*width/(2*Math.PI*norm)
      const equal=div(cross(u.T.first,v.T.first),minus(cross(u.g,v.g)))
      sum=add(sum,scale(mul(equal,[Math.cos(d*center),Math.sin(d*center)]),w))
    })
    base+=sum[0]
    const a=mul(sum,u.g),g=Math.hypot(...u.g)
    curvature+=4*Math.hypot(...a)*g/(1-hi*g)**3
    return {a,g:u.g}
  })
  const at=m=>terms.reduce((s,{a,g})=>s+2*m*div(a,minus(scale(g,m)))[0],base)
  const n=128,h=(hi-lo)/n,error=curvature*h*h/8
  const samples=Array.from({length:n+1},(_,j)=>at(lo+j*h))
  const bound=[Math.min(...samples)-error,Math.max(...samples)+error]
  if(!bound.every(Number.isFinite))throw Error("Unresolved coherence range")
  const out={source:query.source,range:query.range,bound,interpolation_error:error,samples}
  if(query.observed_T){
    const [a,b]=query.observed_T,possible=[]
    for(let i=0;i<n;i++){
      const v=samples[i],d=samples[i+1]-v
      let l=0,r=1
      if(d){
        const x=(a-error-v)/d,y=(b+error-v)/d
        l=Math.max(0,Math.min(x,y));r=Math.min(1,Math.max(x,y))
      }else if(v<a-error||v>b+error)continue
      if(l>r)continue
      const x=lo+(i+l)*h,y=lo+(i+r)*h
      if(possible.length&&x<=possible.at(-1)[1])possible.at(-1)[1]=y
      else possible.push([x,y])
    }
    Object.assign(out,{observed_T:query.observed_T,possible})
  }
  return out
}
