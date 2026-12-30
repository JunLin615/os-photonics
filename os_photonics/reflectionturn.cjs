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
  return function safe(p,t){
    const lo=p*t<=0?0:Math.min(p*p,t*t),hi=Math.max(p*p,t*t),mid=(lo+hi)/2
    let b=mode(eps.at(-1),lo,mid,hi),v=[0,0],r=0
    for(let i=eps.length-2;i>=0;i--){
      const a=mode(eps[i],lo,mid,hi)
      const sum=add(a.y,b.y),size=mag(sum),gap=size-a.r-b.r
      if(!(gap>0))return false
      const f=div(pol==='s'?sub(a.y,b.y):sub(b.y,a.y),sum)
      const s=2*(mag(b.y)*a.r+mag(a.y)*b.r)/(size*gap)
      // Propagate the downstream return within medium b. Bound the
      // exponential derivative by the least attenuation on the segment.
      if(i<thickness.length){
        const d=2*k0*thickness[i],phase=d*b.q[0]
        const decay=Math.exp(-d*b.q[1]),bound=Math.exp(-d*b.attenuation)
        r=bound*(r+mag(v)*Math.min(2,d*b.radius))
        v=mul(v,[decay*Math.cos(phase),decay*Math.sin(phase)])
      }
      const den=add(one,mul(f,v))
      const lower=mag(den)-mag(v)*s-mag(f)*r-s*r
      if(!(lower>0))return false
      const center=div(add(f,v),den)
      r=(mag(sub(one,mul(center,v)))*s+mag(sub(one,mul(center,f)))*r+
        mag(center)*s*r)/lower
      v=center
      b=a
    }
    // Entire argument range below pi/2. A possible reflection zero
    // (including a Brewster crossing) is conservatively unresolved.
    return Math.SQRT2*r<mag(v)
  }
}
