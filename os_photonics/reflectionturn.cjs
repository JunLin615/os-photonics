'use strict'
// Complex disk enclosing reflection over one transverse interval.
// Outgoing roots stay in the first quadrant. As p² grows, Re(q)
// decreases and Im(q) increases even across a transparent cutoff.
const add=([a,b],[c,d])=>[a+c,b+d]
const sub=([a,b],[c,d])=>[a-c,b-d]
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const mag=z=>Math.hypot(...z)
const div=([a,b],[c,d])=>[(a*c+b*d)/(c*c+d*d),(b*c-a*d)/(c*c+d*d)]
const one=[1,0]

module.exports=function turnCheck(media,thickness,k0,pol){
  const eps=media.map(n=>mul(n,n))
  function mode(e,lo,mid,hi){
    function root(t){
      const a=e[0]-t,b=e[1]
      const u=Math.sqrt((Math.hypot(a,b)+Math.abs(a))/2)
      return !u?[0,0]:a>=0?[u,b/(2*u)]:[b/(2*u),u]
    }
    const q=root(mid),first=root(lo),last=root(hi)
    const radius=Math.max(mag(sub(first,q)),mag(sub(last,q)))
    const y=pol==='s'?q:div(q,e) // use p impedance to include grazing
    const r=pol==='s'?radius:radius/mag(e)
    return {q,radius,attenuation:first[1],y,r}
  }
  return function safe(p,t,detail=false){
    const lo=p*t<=0?0:Math.min(p*p,t*t),hi=Math.max(p*p,t*t),mid=(lo+hi)/2
    let b=mode(eps.at(-1),lo,mid,hi),v=[0,0],r=0,w=one,s=0
    for(let i=eps.length-2;i>=0;i--){
      const a=mode(eps[i],lo,mid,hi)
      const sum=add(a.y,b.y),diff=pol==='s'?sub(a.y,b.y):sub(b.y,a.y)
      // Propagate homogeneous numerator and denominator. An internal
      // evanescent reflection can have a pole even for finite external r.
      if(i<thickness.length){
        const d=2*k0*thickness[i],phase=d*b.q[0]
        const decay=Math.exp(-d*b.q[1]),bound=Math.exp(-d*b.attenuation)
        r=bound*(r+mag(v)*Math.min(2,d*b.radius))
        v=mul(v,[decay*Math.cos(phase),decay*Math.sin(phase)])
      }
      const u=add(mul(diff,w),mul(sum,v))
      const z=add(mul(sum,w),mul(diff,v))
      const common=(a.r+b.r)*(mag(w)+s+mag(v)+r)
      const ru=common+mag(diff)*s+mag(sum)*r
      const rz=common+mag(sum)*s+mag(diff)*r
      const scale=Math.max(mag(u),mag(z))
      if(!(scale>0&&Number.isFinite(scale)))return false
      v=[u[0]/scale,u[1]/scale]
      w=[z[0]/scale,z[1]/scale]
      r=ru/scale
      s=rz/scale
      b=a
    }
    if(detail==="power"){
      const upper=mag(w)>s?(mag(v)+r)/(mag(w)-s):Infinity
      const lower=Math.max(0,mag(v)-r)/(mag(w)+s)
      return [lower**2,Math.min(1,upper**2)]
    }
    const half=Math.asin(r/mag(v))+Math.asin(s/mag(w))
    if(!(half<Math.PI/4))return false
    return detail?{center:div(v,w),half}:true
  }
}
