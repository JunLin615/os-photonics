'use strict'
// Exact plane-wave background on a staggered interface between cell rows.
// At each side, extrapolate a half flux step to the same interface.
module.exports=function support(m,step,angle,tm,height,gap) {
  const kx=step*Math.sin(angle*Math.PI/180)
  const phase=n=>2*Math.asin(Math.sqrt((step*n/2)**2-Math.sin(kx/2)**2))
  const a=phase(1),b=phase(m)
  const s=tm?1/(m*m):1
  if(!(a>0&&a<Math.PI&&b>0&&b<Math.PI))throw Error('Unresolved substrate lattice')
  const y=Math.tan(a/2),v=s*Math.tan(b/2)
  const r=(y-v)/(y+v),t=(1+r)*Math.cos(a/2)/Math.cos(b/2)
  const first=height+gap
  function index(j) { return j>=first?m*m:1 }
  function face(j,k) { return 2/(index(j)+index(k)) }
  function incident(cell) {
    const z=cell.z/step-height/2-gap,x=cell.x/step*kx
    if(z>0)return [t*Math.cos(x+b*z),t*Math.sin(x+b*z)]
    return [Math.cos(x+a*z)+r*Math.cos(x-a*z),Math.sin(x+a*z)+r*Math.sin(x-a*z)]
  }
  return {index,face,incident,background:{r,t,kx,host_kz:a,substrate_kz:b,
    balance_error:1-r*r-t*t*s*Math.sin(b)/Math.sin(a)}}
}
