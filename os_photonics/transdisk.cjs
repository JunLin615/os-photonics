'use strict'
const indexAt=require('./materials.cjs').indexAt
// A complex disk [re,im,radius]. Use differences from its center
// for division, and passivity for forward propagation.
const real=x=>[x,0,0]
const one=real(1)
const mag=([x,y])=>Math.hypot(x,y)
const plus=([a,b,c],[x,y,r])=>[a+x,b+y,c+r]
const scale=([x,y,r],s)=>[x*s,y*s,r*Math.abs(s)]
function times(u,v) {
  const [a,b,c]=u,[x,y,r]=v
  return [a*x-b*y,a*y+b*x,c*mag(v)+r*mag(u)+r*c]
}
const unresolved=Symbol('disk touches zero')
function ratio([a,b,c],v) {
  const [x,y,r]=v,h=mag(v)
  if (!(h>r+1e-13)) throw unresolved
  const p=(a*x+b*y)/(h*h),q=(b*x-a*y)/(h*h)
  return [p,q,(c+r*Math.hypot(p,q))/(h-r)]
}
function epsilon(m,a,b) {
  if (m?.model) {
    let result=real(m.epsilon_inf??1)
    for (const [f,c,g] of m.terms) {
      if (m.model==='lorentz') {
        const l=c/b,h=c/a
        const den=[1-(l*l+h*h)/2,-g*(h+l)/2,Math.hypot(h*h-l*l,g*(h-l))/2]
        result=plus(result,ratio(real(f),den))
      } else {
        const x=f*a*a/(a*a-c),y=f*b*b/(b*b-c)
        result=plus(result,[(x+y)/2,0,Math.abs(y-x)/2])
      }
    }
    return result
  }
  const [x,y]=indexAt(m,a),[p,q]=indexAt(m,b)
  const n=[(x+p)/2,(y+q)/2,Math.hypot(p-x,q-y)/2]
  return times(n,n)
}
function longitudinal([a,b,r]) {
  const h=Math.hypot(a,b)
  if (!(h>r+1e-13)) throw unresolved
  // Integrate the derivative of the outgoing root along a straight
  // segment in the closed upper half plane, away from the origin.
  const t=Math.sqrt((h+Math.abs(a))/2)
  const u=a>=0?[t,b/(2*t)]:[b/(2*t),t]
  return [...u,r/(2*Math.sqrt(h-r))]
}
function propagation(q,d,a,b) {
  const [x,y,r]=times(scale(q,2*Math.PI*d),[(1/a+1/b)/2,0,(1/a-1/b)/2])
  if (!(x<1e7)) throw unresolved
  const h=Math.exp(-y)
  return [h*Math.cos(x),h*Math.sin(x),Math.min(2,r*Math.exp(-Math.max(0,y-r)))+1e-13*(1+x)]
}
module.exports=function enclose(media,d,angle,pol) {
  const endpoints=[media[0],media.at(-1)]
  if (!endpoints.every(m=>typeof m==='number' || (Array.isArray(m)&&m[1]===0)))
    throw new RangeError('Transmission disks need transparent constant half spaces')
  const [front,back]=endpoints.map(m=>indexAt(m,1)[0])
  const sx=front*Math.sin(angle*Math.PI/180)
  if (!(Math.abs(sx)<back)) throw new RangeError('Require propagating output')
  return (a,b)=>{
    try {
      const waves=media.map(m=>{
        const e=epsilon(m,a,b), q=longitudinal(plus(e,real(-sx*sx)))
        return {q,y:pol==='s'?q:ratio(e,q)}
      })
      let reflected=real(0),transmitted=one
      for (let i=d.length;i>=0;i--) {
        const u=waves[i].y,v=waves[i+1].y
        const r=ratio(plus(u,scale(v,-1)),plus(u,v))
        const p=i===d.length?one:propagation(waves[i+1].q,d[i],a,b)
        const returning=times(reflected,times(p,p))
        const den=plus(one,times(r,returning))
        reflected=ratio(plus(r,returning),den)
        transmitted=ratio(times(plus(one,r),times(p,transmitted)),den)
      }
      const center=mag(transmitted), radius=transmitted[2]+1e-11*media.length
      const factor=waves.at(-1).y[0]/waves[0].y[0]
      const lo=factor*Math.max(0,center-radius)**2,hi=factor*(center+radius)**2
      if (![lo,hi].every(Number.isFinite)||lo>1) return [0,1]
      return [lo,Math.min(1,hi)]
    } catch(err) {
      if (err===unresolved) return [0,1]
      throw err
    }
  }
}

// Passive complex-disk operations shared with finite-plate process bounds.
module.exports.disk={real,one,plus,scale,times,ratio,longitudinal,unresolved}
