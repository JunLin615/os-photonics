'use strict'
const pi=Math.PI
const check=(ok,msg)=>{ if (!ok) throw new RangeError(msg) }

// Each interface gives limits of log(Y_left / Y_right) / 2.
// Each layer gives the corresponding round-trip phase interval (rad).
module.exports=function disk(interfaces,phases) {
  let x=0,y=0,r=0,tmax=1
  for (let i=interfaces.length-1;i>=0;i--) {
    if (i<phases.length) {
      const [lo,hi]=phases[i]
      const phase=(lo+hi)/2, span=(hi-lo)/2
      check(phase<=1e7,'Phase too large to resolve')
      r+=Math.hypot(x,y)*2*Math.sin(Math.min(pi,span)/2)+1e-12*(1+phase)
      const c=Math.cos(phase),s=Math.sin(phase)
      const old=x
      x=old*c-y*s
      y=old*s+y*c
    }
    const [u,v]=interfaces[i]
    const t=Math.tanh((u+v)/2), delta=Math.tanh(Math.abs(u-v)/2)
    // For actual interface a and phased return z, the remaining
    // lossless power transmission gains (1-a²)/|1+a z|². The disk
    // may extend beyond unity but physical |z|<=1 bounds (a-t)z.
    const dt=Math.max(Math.abs(Math.tanh(u)-t),Math.abs(Math.tanh(v)-t))
    const lower=Math.hypot(1+t*x,t*y)-Math.abs(t)*r-dt-1e-12
    const near=Math.max(0,Math.abs(t)-dt)
    tmax=lower>0 ? Math.min(1,tmax*((1-near)*(1+near)+1e-12)/(lower*lower)) : 1
    const den=(1+t*x)**2+(t*y)**2-(t*r)**2
    if (den<=1e-12 || delta>=1) return [0,1]
    // Image of the disk under (z+t)/(1+t z). Compose with a
    // bounded residual real shift using the hyperbolic addition law.
    x=((x+t)*(1+t*x)+t*(y*y-r*r))/den
    y=y*(1-t*t)/den
    r=r*(1-t*t)/den+2*delta/(1-delta)+1e-12
    if (![x,y,r].every(Number.isFinite)) return [0,1]
    if (r>=1+Math.hypot(x,y)) { x=0; y=0; r=1 }
  }
  const m=Math.hypot(x,y)
  if (m-r>1) return [0,1]
  return [Math.max(1-tmax,Math.max(0,m-r)**2),Math.min(1,m+r)**2]
}

