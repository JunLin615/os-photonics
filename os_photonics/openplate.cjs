'use strict'
// Exact plane-wave background on a staggered interface between cell rows.
// At each side, extrapolate a half flux step to the same interface.
module.exports=function support(m,step,angle,tm,height,gap,below,coordinate='phase') {
  if(!['phase','gradient'].includes(coordinate)||(coordinate==='gradient'&&step*m>=2))
    throw Error('Require phase or gradient and resolved substrate pitch')
  const physical=step*(below?m:1)*Math.sin(angle*Math.PI/180)
  const kx=coordinate==='gradient'?2*Math.asin(physical/2):physical
  const direction={coordinate,phase_q:kx/step,gradient_q:2*Math.sin(kx/2)/step}
  const phase=n=>2*Math.asin(Math.sqrt((step*n/2)**2-Math.sin(kx/2)**2))
  const a=phase(1),b=phase(m)
  const first=height+gap
  const s=tm?1/(m*m):1
  if(below) {
    if(!(b>0&&b<Math.PI))throw Error('Unresolved substrate illumination')
    const diff=(step/2)**2-Math.sin(kx/2)**2
    const ev=diff<0,u=ev?2*Math.asinh(Math.sqrt(-diff)):a
    direction.evanescent=ev
    direction.continuum_evanescent=Math.abs(physical)>step
    const y=ev?0:Math.tan(u/2),z=ev?Math.tanh(u/2):0,v=s*Math.tan(b/2)
    const den=(v+y)**2+z*z
    const R=[(v*v-y*y-z*z)/den,-2*v*z/den]
    const factor=Math.cos(b/2)/(ev?Math.cosh(u/2):Math.cos(u/2))
    const T=[(1+R[0])*factor,R[1]*factor]
    const flux=ev?0:Math.sin(u)/(s*Math.sin(b))
    const norm=([x,y])=>x*x+y*y
    if(!Number.isFinite(norm(T)))throw Error('Unresolved transmission')
    function drive(cell) {
      const h=cell.z/step-height/2-gap,x=cell.x/step*kx
      const d=h>0?x+b*h:x-(ev?0:u*h)
      const [p,q]=h>0?R:T
      const gain=(h<0&&ev?Math.exp(u*h):1)/Math.sqrt(s*m)
      return [p*Math.cos(d)-q*Math.sin(d)+(h>0?Math.cos(x-b*h):0),
        q*Math.cos(d)+p*Math.sin(d)+(h>0?Math.sin(x-b*h):0)].map(v=>v*gain)
    }
    return {index,face,incident:drive,background:{...direction,r:R,t:T,kx,host_kz:ev?[0,u]:[u,0],
      substrate_kz:b,incidence_side:'substrate',balance_error:1-norm(R)-norm(T)*flux}}
  }
  if(!(a>0&&a<Math.PI&&b>0&&b<Math.PI))throw Error('Unresolved substrate lattice')
  const y=Math.tan(a/2),v=s*Math.tan(b/2)
  const r=(y-v)/(y+v),t=(1+r)*Math.cos(a/2)/Math.cos(b/2)
  function index(j) { return j>=first?m*m:1 }
  function face(j,k) { return 2/(index(j)+index(k)) }
  function incident(cell) {
    const z=cell.z/step-height/2-gap,x=cell.x/step*kx
    if(z>0)return [t*Math.cos(x+b*z),t*Math.sin(x+b*z)]
    return [Math.cos(x+a*z)+r*Math.cos(x-a*z),Math.sin(x+a*z)+r*Math.sin(x-a*z)]
  }
  return {index,face,incident,background:{...direction,r,t,kx,host_kz:a,substrate_kz:b,
    balance_error:1-r*r-t*t*s*Math.sin(b)/Math.sin(a)}}
}
