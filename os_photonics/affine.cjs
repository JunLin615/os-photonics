'use strict'
const disk=require('./reflectiondisk.cjs')

// Track the radius L of all linear terms and the residual radius E.
// Save local derivatives, then propagate the real power sensitivity
// backwards once. This keeps phase perturbations tangent to the circle.
module.exports=function affine(interfaces,phases) {
  const baseline=disk(interfaces,phases)
  const tape=[],shared=phases.map(()=>0)
  let x=0,y=0,L=0,E=0
  for(let i=interfaces.length-1;i>=0;i--) {
    if(i<phases.length) {
      const [lo,hi]=phases[i],phase=(lo+hi)/2,h=(hi-lo)/2
      const c=Math.cos(phase),s=Math.sin(phase),old=x
      x=c*x-s*y
      y=s*old+c*y
      const m=Math.hypot(x,y)
      // Rotate residual exactly. Cross term is bounded by h L.
      E+=h*L+m*h*h/2+1e-12*(1+Math.abs(phase))
      L+=h*m
      tape.push([c,s,-h*y,h*x,i,h])
    }
    const [u,v]=interfaces[i],t=Math.tanh((u+v)/2)
    const d=Math.tanh(Math.abs(u-v)/2)
    const a=1+t*x,b=t*y,D=a*a+b*b
    const reach=Math.abs(t)*(L+E)/Math.sqrt(D)
    if(!(reach<.99&&d<.99&&D>1e-12))return baseline
    // F(z+e)-F(z) = F'(z) e / (1 + t e/(1+t z)).
    const gain=(1-t*t)/D
    E=gain*(E+(L+E)*reach/(1-reach))+1e-12
    L*=gain
    const X=((x+t)*a+t*y*y)/D,Y=(1-t*t)*y/D
    x=X
    y=Y
    // A real hyperbolic shift commutes with the nominal interface.
    // For |actual return|<=1 the change is d*(1-z²)/(1+d*z).
    const dx=d*(1-x*x+y*y),dy=-2*d*x*y
    E+=d*((1+Math.hypot(x,y))*(L+E)+2*d/(1-d))+1e-12
    L+=Math.hypot(dx,dy)
    tape.push([gain*(a*a-b*b)/D,-2*gain*a*b/D,dx,dy])
  }
  let gx=2*x,gy=2*y,support=0,common=0
  for(let j=tape.length-1;j>=0;j--) {
    const [a,b,dx,dy,i,h]=tape[j]
    const coeff=gx*dx+gy*dy
    support+=Math.abs(coeff)
    if(h>0) {
      const offset=Math.min(h,phases[i][2])
      shared[i]=coeff*(offset/h)
      const part=coeff*(Math.min(h-offset,phases[i][3])/h)
      support-=Math.abs(part)
      common+=part
    }
    const old=gx
    gx=a*gx+b*gy
    gy=a*gy-b*old
  }
  const R=x*x+y*y,r=support+Math.abs(common)+2*Math.hypot(x,y)*E+1e-11
  const low=Math.max(baseline[0],R-r)
  const high=Math.min(baseline[1],R+r+(L+E)**2)
  if(low>high) return baseline
  const result=[low,high]
  // For shared unit errors u, F <= high - Σ(|c_i|-c_i u_i).
  // Clipping by the disk would invalidate this correction.
  if(high<baseline[1]) result.shared=shared
  return result
}
