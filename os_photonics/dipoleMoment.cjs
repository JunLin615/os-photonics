'use strict'
const tau=2*Math.PI
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
// Exact first angular moment of the point-dipole far field.
// Diagonal terms are even. Pair terms use the odd l=1,3 harmonics.
function firstMoment(moments,k) {
  const out=[0,0,0]
  const imag=([x,y],[a,b])=>y*a-x*b
  const project=(p,u)=>[0,1].map(i=>dot(u,p.map(z=>z[i])))
  for(let i=0;i<moments.length;i++)for(let j=0;j<i;j++){
    const r=moments[i].center_nm.map((x,l)=>x-moments[j].center_nm[l])
    const d=Math.hypot(...r),t=k*d
    if(!d)continue
    const n=r.map(x=>x/d),p=moments[i].moment_nm3,q=moments[j].moment_nm3
    const x=project(p,n),y=project(q,n)
    let j1,A,j3
    if(t<.5){
      function series(l,start){
        let sum=start,v=start
        for(let m=1;m<=7;m++){
          v*=-t*t/(2*m*(2*l+2*m+1))
          sum+=v
        }
        return sum
      }
      j1=series(1,t/3)
      A=series(2,t/15)
      j3=series(3,t**3/105)
    }else{
      const j0=Math.sin(t)/t
      j1=(j0-Math.cos(t))/t
      A=(3*j1/t-j0)/t
      j3=5*A-j1
    }
    const along=(j1-A)*p.reduce((v,z,l)=>v+imag(z,q[l]),0)+j3*imag(x,y)
    for(let l=0;l<3;l++)out[l]+=along*n[l]-A*(imag(p[l],y)+imag(x,q[l]))
  }
  return out.map(v=>4*tau*k**4*v)
}


module.exports=firstMoment
