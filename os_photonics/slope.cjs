'use strict'

const {indexAt}=require('./materials.cjs')
const check=(ok,msg)=>{ if (!ok) throw new RangeError(msg) }

// Compile a lossless, all-propagating film at one vacuum wavelength.
// Complex reflection and every thickness derivative cost O(layer count).
module.exports=function slope(stack,{wavelength_nm:w,angle_deg,polarization}) {
  const {incident_n=1,substrate_n,layers}=stack
  check(['s','p'].includes(polarization) && Number.isFinite(w) && w>0 &&
    Number.isFinite(angle_deg) && Math.abs(angle_deg)<90,'Invalid coating sample')
  const n=[incident_n,...layers.map(l=>l.n),substrate_n].map(spec=>{
    const [v,k]=indexAt(spec,w)
    check(k===0,'Lossless materials only')
    return v
  })
  const sx=n[0]*Math.sin(angle_deg*Math.PI/180)
  const q=n.map(v=>Math.sqrt((v-sx)*(v+sx)))
  check(q.every(v=>v>1e-6),'Propagating layers only')
  const y=q.map((v,i)=>polarization==='p'?n[i]*n[i]/v:v)
  const r=y.slice(1).map((v,i)=>(y[i]-v)/(y[i]+v))
  const k=layers.map((_,i)=>4*Math.PI*q[i+1]/w)
  const N=k.length
  const arr=()=>new Float64Array(N)
  const dx=arr(),dy=arr(),bx=arr(),by=arr()
  return d=>{
    let x=r[N],z=0
    for (let j=N-1;j>=0;j--) {
      const phase=k[j]*d[j], s=Math.sin(phase),c=Math.cos(phase)
      const a=r[j],u=c*x-s*z,v=c*z+s*x
      const f=1+a*u,g=a*v,inv=1/(f*f+g*g)
      x=((a+u)*f+v*g)*inv
      z=(v*f-(a+u)*g)*inv
      // Local derivative (1-a²)/(1+a(u+iv))², multiplied by
      // i k (u+iv) for thickness, or exp(i phase) for the next return.
      const b=(1-a*a)*inv*inv
      const re=b*(f*f-g*g),im=-2*b*f*g
      dx[j]=-k[j]*(re*v+im*u)
      dy[j]= k[j]*(re*u-im*v)
      bx[j]=re*c-im*s
      by[j]=im*c+re*s
    }
    let re=2*x,im=-2*z
    const gradient=arr()
    for (let j=0;j<N;j++) {
      gradient[j]=re*dx[j]-im*dy[j]
      const t=re*bx[j]-im*by[j]
      im=im*bx[j]+re*by[j]
      re=t
    }
    const R=x*x+z*z
    check(Number.isFinite(R) && R<=1+1e-9 && gradient.every(Number.isFinite),'Unresolved reflection gradient')
    return {R,gradient}
  }
}
