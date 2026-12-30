'use strict'
// Symmetric projected correction on a radial quadratic density.
module.exports=function radial(sites,k,diameter) {
  const r=sites.map(s=>s.point.map(x=>x-(diameter-1)/2))
  const s=r.map(v=>v.reduce((a,x)=>a+x*x,0))
  const sum=f=>sites.reduce((a,t,i)=>a+t.fill*f(i),0)
  const mass=sum(()=>1),mean=sum(i=>s[i])/mass
  const X=s.map(x=>x-mean),W=sum(i=>X[i]**2),dual=X.map(x=>x/W)
  if(!(W>1e-10))throw Error('Unresolved radial density')
  const K=k*diameter/2,C=Math.cos(K),P=C+K*Math.sin(K)
  const Y=Array.from({length:3},()=>new Float64Array(3*r.length))
  for(const [i,v] of r.entries()){
    const q=k*Math.sqrt(s[i]),q2=q*q
    const F=(K*K-q2)*P+2*K*K*C-6*P
    let a=0,b=0,t=1
    for(let h=0;h<=18;h++){
      a+=t*(2*h+2)/(2*h+3)
      b+=t*2*h/(2*h+3)
      t*=-q2/((2*h+2)*(2*h+3))
    }
    for(let m=0;m<3;m++)for(let n=0;n<3;n++)
      Y[n][3*i+m]=-4*Math.PI/(k*k)*((F*a+4)*(m===n)-(s[i]?F*b*v[m]*v[n]/s[i]:0))
    for(const [j,w] of r.entries()){
      if(i===j)continue
      const u=w.map((x,l)=>x-v[l]),d=Math.hypot(...u),t=k*d
      const c=Math.cos(t),sn=Math.sin(t)
      const A=(t*t-1)*c-t*sn,B=((3-t*t)*c+3*t*sn)/(d*d)
      for(let m=0;m<3;m++)for(let n=0;n<3;n++)
        Y[n][3*i+m]+=sites[j].fill*(X[j]-X[i])*(A*(m===n)+B*u[m]*u[n])/d**3
    }
  }
  for(const y of Y)for(let l=0;l<3;l++){
    const c=sum(i=>y[3*i+l])/mass
    const u=sum(i=>X[i]*y[3*i+l])/2
    for(let i=0;i<r.length;i++)y[3*i+l]-=c+u*dual[i]
  }
  return function update(p,y){
    for(let n=0;n<3;n++)for(let t=0;t<2;t++){
      const z=Y[n]
      let a=0,b=0
      for(let i=0;i<r.length;i++)a+=dual[i]*p[6*i+2*n+t]
      for(let j=0;j<z.length;j++)b+=z[j]*p[2*j+t]
      for(let i=0;i<r.length;i++)y[6*i+2*n+t]+=b*dual[i]
      for(let j=0;j<z.length;j++)y[2*j+t]+=a*z[j]
    }
  }
}
