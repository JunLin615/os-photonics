'use strict'
// Trace-free quadratic densities in pitch units, real principal value.
const forms=[
  [1,-1,0,0,0,0],[1,1,-2,0,0,0],
  [0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1]
].map(([a,b,c,d,e,f])=>[[a,d,e],[d,b,f],[e,f,c]])
function harmonic(H,v,k,K){
  const q=k*Math.hypot(...v)
  function regular(l,start){
    let sum=start,t=start
    for(let i=1;i<=18;i++){
      t*=-q*q/(2*i*(2*l+2*i+1))
      sum+=t
    }
    return sum
  }
  const P=Math.cos(K)+K*Math.sin(K)
  const Q=15*P-6*K*K*Math.cos(K)-K**3*Math.sin(K)
  const a=Q*regular(2,1/15),b=Q*regular(3,1/105),c=Q*regular(4,1/945)
  const A=P*(regular(0,1)-regular(1,1/3)),B=P*regular(2,1/15)
  const grad=H.map(row=>2*row.reduce((t,x,l)=>t+x*v[l],0))
  const f=grad.reduce((t,x,l)=>t+x*v[l],0)/2
  return H.map((row,m)=>row.map((h,n)=>4*Math.PI*(
    f*((a-b-A)*(m===n)+(c-B)*k*k*v[m]*v[n])
    -b*(grad[m]*v[n]+grad[n]*v[m])+2*h*(a-1)/(k*k))))
}
module.exports=function correction(sites,k,diameter){
  const r=sites.map(s=>s.point.map(x=>x-(diameter-1)/2))
  const sum=f=>sites.reduce((a,t,i)=>a+t.fill*f(i),0)
  const mass=sum(()=>1)
  const radius=r.map(v=>v.reduce((a,x)=>a+x*x,0))
  const mean=sum(i=>radius[i])/mass
  const radial=radius.map(x=>x-mean),W=sum(i=>radial[i]**2)
  const X=forms.map(H=>r.map(v=>H.reduce((s,row,m)=>
    s+v[m]*row.reduce((t,h,n)=>t+h*v[n],0),0)))
  const R=X.map(x=>{
    const w=sum(i=>x[i]**2)
    if(!(w>1e-10&&W>1e-10))throw Error('Unresolved quadratic density')
    return x.map(t=>t/w)
  })
  const Y=Array.from({length:15},()=>new Float64Array(3*r.length))
  for(const [i,v] of r.entries()){
    forms.forEach((H,l)=>{
      const exact=harmonic(H,v,k,k*diameter/2)
      for(let m=0;m<3;m++)for(let n=0;n<3;n++)Y[3*l+n][3*i+m]=-exact[m][n]
    })
    for(const [j,w] of r.entries()){
      if(i===j)continue
      const u=w.map((x,l)=>x-v[l]),d=Math.hypot(...u),t=k*d
      const c=Math.cos(t),sn=Math.sin(t)
      const A=(t*t-1)*c-t*sn,B=((3-t*t)*c+3*t*sn)/(d*d)
      for(let m=0;m<3;m++)for(let n=0;n<3;n++){
        const g=sites[j].fill*(A*(m===n)+B*u[m]*u[n])/d**3
        for(let l=0;l<5;l++)Y[3*l+n][3*i+m]+=g*(X[l][j]-X[l][i])
      }
    }
  }
  for(const y of Y)for(let m=0;m<3;m++){
    const c=sum(i=>y[3*i+m])/mass
    const u=sum(i=>radial[i]*y[3*i+m])/W
    const coeff=X.map(x=>sum(i=>x[i]*y[3*i+m])/2)
    for(let i=0;i<r.length;i++){
      y[3*i+m]-=c+u*radial[i]
      for(let l=0;l<5;l++)y[3*i+m]-=coeff[l]*R[l][i]
    }
  }
  return function update(p,y){
    for(let l=0;l<5;l++)for(let n=0;n<3;n++)for(let t=0;t<2;t++){
      const z=Y[3*l+n],dual=R[l]
      let a=0,b=0
      for(let i=0;i<r.length;i++)a+=dual[i]*p[6*i+2*n+t]
      for(let j=0;j<z.length;j++)b+=z[j]*p[2*j+t]
      for(let i=0;i<r.length;i++)y[6*i+2*n+t]+=b*dual[i]
      for(let j=0;j<z.length;j++)y[2*j+t]+=a*z[j]
    }
  }
}
module.exports.harmonic=harmonic
