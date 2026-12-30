'use strict'
// Real symmetric LHS update that makes the spherical principal-value
// interaction exact on polarization densities linear in position.
module.exports=function linear(sites,k,diameter){
  const r=sites.map(s=>s.point.map(x=>x-(diameter-1)/2))
  const W=r.reduce((s,v,i)=>s+sites[i].fill*v[0]**2,0)
  const K=k*diameter/2,P=Math.cos(K)+K*Math.sin(K),Q=P-K*K*Math.cos(K)/3
  const Y=Array.from({length:9},()=>new Float64Array(3*r.length))
  for(const [i,v] of r.entries()){
    const d=Math.hypot(...v),q=k*d
    if(!d)continue
    // j_l(q)/q^l by series, q <= 4.
    function j(l,start){
      let sum=start,t=start
      for(let h=1;h<=18;h++){
        t*=-q*q/(2*h*(2*l+2*h+1))
        sum+=t
      }
      return sum
    }
    const a=j(0,1),b=j(1,1/3),c=j(2,1/15),e=j(3,1/105)
    const A=3*Q*(b-c)-P*(a-b),B=(3*Q*e-P*c)*k*k,D=-3*Q*c
    for(let m=0;m<3;m++)for(let n=0;n<3;n++)for(let l=0;l<3;l++)
      Y[3*n+l][3*i+m]=-4*Math.PI*(v[l]*(A*(m===n)+B*v[m]*v[n])+
        D*((m===l)*v[n]+(n===l)*v[m]))
    for(const [h,w] of r.entries()){
      if(i===h)continue
      const u=w.map((x,l)=>x-v[l]),s=Math.hypot(...u),t=k*s
      const C=Math.cos(t),S=Math.sin(t)
      const a=(t*t-1)*C-t*S,b=((3-t*t)*C+3*t*S)/(s*s)
      for(let m=0;m<3;m++)for(let n=0;n<3;n++){
        const g=sites[h].fill*(a*(m===n)+b*u[m]*u[n])/(s*s*s)
        for(let l=0;l<3;l++)Y[3*n+l][3*i+m]+=g*u[l]
      }
    }
  }
  // X columns are fill*r_l in component n. R=r_l/W gives R^T X=I.
  // H=Z R^T+R Z^T with Z=Y-R X^T Y/2.
  const Z=Y.map(y=>{
    const z=y.slice()
    for(let m=0;m<3;m++)for(let l=0;l<3;l++){
      let dot=0
      for(let i=0;i<r.length;i++)dot+=sites[i].fill*r[i][l]*y[3*i+m]
      for(let i=0;i<r.length;i++)z[3*i+m]-=.5*dot*r[i][l]/W
    }
    return z
  })
  return function apply(p,y){
    for(let n=0;n<3;n++)for(let l=0;l<3;l++)for(let t=0;t<2;t++){
      const z=Z[3*n+l]
      let a=0,b=0
      for(let i=0;i<r.length;i++)a+=r[i][l]*p[6*i+2*n+t]/W
      for(let j=0;j<z.length;j++)b+=z[j]*p[2*j+t]
      for(let i=0;i<r.length;i++)y[6*i+2*n+t]+=b*r[i][l]/W
      for(let j=0;j<z.length;j++)y[2*j+t]+=a*z[j]
    }
  }
}
