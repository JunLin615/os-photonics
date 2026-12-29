'use strict'
const film=require('./film.cjs')
const indexAt=require('./materials.cjs').indexAt
const pi=Math.PI
const check=(ok,msg)=>{ if (!ok) throw new RangeError(msg) }

// Enclose tangential reflection over an interval by a complex disk.
// The physical intersection with the unit disk is implicit throughout.
function bound(n,d,w,pol,a,b,f,g) {
  function edge(deg) {
    const s=n[0]*Math.sin(deg*pi/180)
    const q=n.map(v=>Math.sqrt((v-s)*(v+s)))
    check(q.every((v,j)=>v>1e-5*n[j]),'Requires propagating layers away from cutoff')
    const y=q.map((v,j)=>Math.log(pol==='s'?v:n[j]*n[j]/v))
    return {q,y}
  }
  const l=edge(a), h=edge(b)
  let x=0,y=0,r=0
  for (let i=d.length;i>=0;i--) {
    if (i<d.length) {
      const k=4*pi*d[i]/w
      const phase=k*(g*l.q[i+1]+f*h.q[i+1])/2
      const span=k*(g*l.q[i+1]-f*h.q[i+1])/2
      check(phase<=1e7,'Phase too large to resolve')
      r+=Math.hypot(x,y)*2*Math.sin(Math.min(pi,span)/2)+1e-12*(1+phase)
      const c=Math.cos(phase),s=Math.sin(phase)
      const old=x
      x=old*c-y*s
      y=old*s+y*c
    }
    // Endpoint extrema are exact: d(log q_i/q_j)/d(s^2)
    // has constant sign. The p ratio reverses that sign.
    const u=(l.y[i]-l.y[i+1])/2, v=(h.y[i]-h.y[i+1])/2
    const t=Math.tanh((u+v)/2), delta=Math.tanh(Math.abs(u-v)/2)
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
  return [Math.max(0,m-r)**2,Math.min(1,m+r)**2]
}

module.exports=function anglebound({stack,wavelength_nm:w,polarization,range_deg,
  scale_range=[1,1],quantity='T',limit,max_depth=12,max_intervals=2048}) {
  check(['R','T'].includes(quantity) && ['s','p'].includes(polarization) &&
    Number.isFinite(limit) && limit>=0 && limit<=1,'Expected R or T and a power ceiling')
  check(Array.isArray(range_deg) && range_deg.length===2 && range_deg.every(Number.isFinite)
    && range_deg[0]>=0 && range_deg[0]<range_deg[1] && range_deg[1]<90,'Expected 0 <= a < b < 90')
  check(Number.isInteger(max_depth) && max_depth>=0 && max_depth<=24 &&
    Number.isInteger(max_intervals) && max_intervals>=1 && max_intervals<=16384,
    'Invalid subdivision limits')
  check(Number.isFinite(w) && w>0,'Invalid wavelength')
  const {incident_n=1,layers=[],substrate_n}=stack
  const n=[incident_n,...layers.map(l=>l.n),substrate_n].map(spec=>{
    const [v,k]=indexAt(spec,w)
    check(k===0 && v>=1e-3 && v<=1e3,'Require lossless indices in [0.001,1000]')
    return v
  })
  check(Array.isArray(scale_range) && scale_range.length===2 &&
    scale_range.every(Number.isFinite) && scale_range[0]>0 && scale_range[1]>=scale_range[0],
    'Expected positive ordered thickness scale endpoints')
  const d=layers.map(l=>l.thickness_nm)
  check((layers.length+1)*max_intervals<=1e6,'Angular subdivision budget exceeded')
  let peak=null
  const cache=new Map(), intervals=[]
  function sample(angle_deg,scale) {
    const key=angle_deg+','+scale
    if (!cache.has(key)) {
      const scaled=layers.map(l=>({...l,thickness_nm:l.thickness_nm*scale}))
      const result=film({...stack,layers:scaled,wavelength_nm:w,angle_deg,polarization})
      const value=result[quantity]
      check(Math.abs(result.balance_error)<1e-8 && Number.isFinite(value),'Unresolved film')
      cache.set(key,value)
      if (!peak || value>peak.value) peak={angle_deg,scale,value}
    }
    return cache.get(key)
  }
  let leaves=1
  function visit(a,b,f,g,depth) {
    const mid=(a+b)/2, centre=f+(g-f)/2
    const values=[sample(a,f),sample(mid,centre),sample(b,g)]
    if (f!==g) values.push(sample(a,g),sample(b,f))
    const [lo,hi]=bound(n,d,w,polarization,a,b,f,g)
    const [min,max]=quantity==='R'?[lo,hi]:[1-hi,1-lo]
    check(values.every(v=>v>=min-1e-9 && v<=max+1e-9),'Inconsistent interval and samples')
    const observed=Math.max(...values)
    const status=observed>limit?'violation':max<limit-1e-10?'bounded':'unresolved'
    if (status==='unresolved' && depth<max_depth && leaves<max_intervals && a<mid && mid<b) {
      leaves++
      // Split the larger fraction of the starting rectangle.
      const angular=(b-a)/(range_deg[1]-range_deg[0])
      if (f<centre && centre<g && (g-f)>angular*(scale_range[1]-scale_range[0])) {
        visit(a,b,f,centre,depth+1)
        visit(a,b,centre,g,depth+1)
      } else {
        visit(a,mid,f,g,depth+1)
        visit(mid,b,f,g,depth+1)
      }
    } else intervals.push({scale_range:[f,g],range_deg:[a,b],min,max,observed,status})
  }
  visit(...range_deg,...scale_range,0)
  const unresolved=intervals.filter(i=>i.status==='unresolved').length
  return {quantity,limit,scale_range,range_deg,wavelength_nm:w,polarization,peak,unresolved,
    status:peak.value>limit?'violation':unresolved?'unresolved':'bounded',
    evaluations:cache.size,intervals}
}
