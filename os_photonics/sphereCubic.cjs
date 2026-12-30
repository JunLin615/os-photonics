'use strict'
// Seven real, mutually orthogonal solid harmonics of degree three.
// Represent each by a short sum of products w*x_i*x_j*x_k.
const forms=[[[1,0,1,2]]]
for(let i=0;i<3;i++){
  const j=(i+1)%3,k=(i+2)%3
  forms.push([[2,i,i,i],[-3,i,j,j],[-3,i,k,k]],[[1,i,j,j],[-1,i,k,k]])
}
// Complete the cubic subspace with r² times each Cartesian coordinate.
for(let i=0;i<3;i++) forms.push([0,1,2].map(j=>[1,i,j,j]))
function jet(form,v){
  const grad=[0,0,0],hess=new Float64Array(9)
  let f=0
  for(const [w,...p] of form){
    f+=w*v[p[0]]*v[p[1]]*v[p[2]]
    for(let a=0;a<3;a++){
      const i=p[a],j=p[(a+1)%3],k=p[(a+2)%3]
      grad[i]+=w*v[j]*v[k]
      hess[3*i+j]+=w*v[k]
      hess[3*i+k]+=w*v[j]
    }
  }
  return {f,grad,hess}
}
// Real dyadic integral of (H(source)-H(target)) over a sphere.
function integral(form,v,k,K,shift=0){
  const q=k*Math.hypot(...v),q2=q*q
  function regular(l,start){
    let t=start,s=t
    for(let n=1;n<=20;n++){
      t*=-q2/(2*n*(2*l+2*n+1))
      s+=t
    }
    return s
  }
  const {f,grad,hess}=jet(form,v)
  const P=Math.cos(K)+K*Math.sin(K)
  const axis=forms.indexOf(form)-7
  if(axis>=0){
    const R=K/k,scale=shift+10/(k*k)
    const Q=(R*R-scale)*(3*P-K*K*Math.cos(K))+2*R*R*P
    const a=Q*regular(1,1/3),b=Q*regular(2,1/15),c=Q*regular(3,1/105)
    const A=P*(regular(0,1)-regular(1,1/3)),B=P*regular(2,1/15)
    const x=v[axis],h=f-shift*x
    const result=new Float64Array(9)
    for(let m=0;m<3;m++)for(let n=0;n<3;n++)
      result[3*m+n]=4*Math.PI*(
        (x*(a-b+10/(k*k))-h*A)*(m===n)+(x*c-h*B)*k*k*v[m]*v[n]
        -b*((m===axis)*v[n]+(n===axis)*v[m])-hess[3*m+n]/(k*k))
    return result
  }
  const Q=(105-45*K*K+K**4)*Math.cos(K)+(105*K-10*K**3)*Math.sin(K)
  const a=Q*regular(3,1/105),b=Q*regular(4,1/945),c=Q*regular(5,1/10395)
  const d=a-b-P*(regular(0,1)-regular(1,1/3)),e=k*k*(c-P*regular(2,1/15))
  const result=new Float64Array(9)
  for(let m=0;m<3;m++)for(let n=0;n<3;n++)
    result[3*m+n]=4*Math.PI*(f*(d*(m===n)+e*v[m]*v[n])+
      (a-1)*hess[3*m+n]/(k*k)-b*(grad[m]*v[n]+grad[n]*v[m]))
  return result
}
module.exports=function cubic(sites,k,diameter){
  const r=sites.map(s=>s.point.map(t=>t-(diameter-1)/2))
  const sum=f=>sites.reduce((a,s,i)=>a+s.fill*f(i),0)
  const W=sum(i=>r[i][0]**2)
  const shift=sum(i=>r[i][0]**2*r[i].reduce((a,x)=>a+x*x,0))/W
  const X=forms.map((form,l)=>r.map(v=>jet(form,v).f-(l>=7?shift*v[l-7]:0)))
  const R=X.map(x=>{
    const w=sum(i=>x[i]**2)
    if(!(w>1e-10&&W>1e-10))throw Error('Unresolved cubic density')
    return x.map(t=>t/w)
  })
  const Y=Array.from({length:3*forms.length},()=>new Float64Array(3*r.length))
  for(const [i,v] of r.entries()){
    forms.forEach((form,l)=>{
      const exact=integral(form,v,k,k*diameter/2,shift)
      for(let m=0;m<3;m++)for(let n=0;n<3;n++)Y[3*l+n][3*i+m]=-exact[3*m+n]
    })
    for(const [j,w] of r.entries()){
      if(i===j)continue
      const u=w.map((x,h)=>x-v[h]),d=Math.hypot(...u),t=k*d
      const c=Math.cos(t),s=Math.sin(t)
      const A=(t*t-1)*c-t*s,B=((3-t*t)*c+3*t*s)/(d*d)
      for(let m=0;m<3;m++)for(let n=0;n<3;n++){
        const g=sites[j].fill*(A*(m===n)+B*u[m]*u[n])/d**3
        for(let l=0;l<X.length;l++)Y[3*l+n][3*i+m]+=g*(X[l][j]-X[l][i])
      }
    }
  }
  // Preserve the linear update. Even modes are orthogonal by inversion.
  for(const y of Y)for(let m=0;m<3;m++){
    const lower=[0,1,2].map(h=>sum(i=>r[i][h]*y[3*i+m])/W)
    const coeff=X.map(x=>sum(i=>x[i]*y[3*i+m])/2)
    for(let i=0;i<r.length;i++){
      for(let h=0;h<3;h++)y[3*i+m]-=lower[h]*r[i][h]
      for(let l=0;l<X.length;l++)y[3*i+m]-=coeff[l]*R[l][i]
    }
  }
  return function update(p,y){
    for(let l=0;l<X.length;l++)for(let n=0;n<3;n++)for(let t=0;t<2;t++){
      const z=Y[3*l+n],dual=R[l]
      let a=0,b=0
      for(let i=0;i<r.length;i++)a+=dual[i]*p[6*i+2*n+t]
      for(let j=0;j<z.length;j++)b+=z[j]*p[2*j+t]
      for(let i=0;i<r.length;i++)y[6*i+2*n+t]+=b*dual[i]
      for(let j=0;j<z.length;j++)y[2*j+t]+=a*z[j]
    }
  }
}
module.exports.integral=integral
module.exports.forms=forms
