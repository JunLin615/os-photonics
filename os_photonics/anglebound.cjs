'use strict'
const configure=require('./stackdisk.cjs')
const indexAt=require('./materials.cjs').indexAt
const pi=Math.PI
const check=(ok,msg)=>{ if (!ok) throw new RangeError(msg) }

// Enclose tangential reflection over an interval by a complex disk.
// The physical intersection with the unit disk is implicit throughout.
function bound(bounds,n,d,w,pol,a,b,f,g) {
  function edge(deg) {
    const s=n[0]*Math.sin(deg*pi/180)
    const q=n.map(v=>Math.sqrt((v-s)*(v+s)))
    check(q.every((v,j)=>v>1e-5*n[j]),'Requires propagating layers away from cutoff')
    const y=q.map((v,j)=>Math.log(pol==='s'?v:n[j]*n[j]/v))
    return {q,y}
  }
  const l=edge(a), h=edge(b)
  // The derivative of log(q_i/q_j) in sin²(angle) has constant sign.
  // For p the ratio is inverted and multiplied by a constant.
  const interfaces=n.slice(1).map((_,i)=>[l,h].map(e=>(e.y[i]-e.y[i+1])/2))
  const phases=d.map((v,i)=>[f*h.q[i+1],g*l.q[i+1]].map(z=>4*pi*v*z/w))
  return bounds(interfaces,phases)
}

// A finite wavelength interval uses the full ranges, including any
// buried table knots. No extremum is inferred from a few film solves.
function spectralPanel(media,pair) {
  const [left,right]=pair
  const limits=media.map(m=>{
    check(!m?.model,'Use constants or linear index tables for wavelength intervals')
    const values=[indexAt(m,left),indexAt(m,right)]
    for (const [w,v,k] of m?.samples??[]) if (left<w && w<right) values.push([v,k])
    let min=Infinity,max=0
    for (const [v,k] of values) {
      check(k===0 && v>=0.001 && v<=1000,'Expected transparent index across pump band')
      min=Math.min(min,v)
      max=Math.max(max,v)
    }
    return [min,max]
  })
  return (bounds,d,pol,a,b,f,g)=>{
    const s0=limits[0][0]*Math.sin(a*pi/180)
    const s1=limits[0][1]*Math.sin(b*pi/180)
    const yl=[],yh=[],phases=[]
    for (let i=0;i<limits.length;i++) {
      const [lo,hi]=limits[i]
      const q0=Math.sqrt((lo-s1)*(lo+s1)), q1=Math.sqrt((hi-s0)*(hi+s0))
      if (!(q0>1e-5*hi)) return [0,1]
      yl.push(Math.log(pol==='s'?q0:lo*lo/q1))
      yh.push(Math.log(pol==='s'?q1:hi*hi/q0))
      if (i>0 && i<=d.length)
        phases.push([4*pi*d[i-1]*f*q0/right,4*pi*d[i-1]*g*q1/left])
    }
    const interfaces=yl.slice(1).map((_,i)=>[(yl[i]-yh[i+1])/2,(yh[i]-yl[i+1])/2])
    return bounds(interfaces,phases)
  }
}

module.exports=function anglebound({stack,wavelength_nm:w,polarization,range_deg,
  wavelength_range_nm=[w,w],scale_range=[1,1],quantity='T',limit,max_depth=12,max_intervals=2048}) {
  check(['R','T'].includes(quantity) && ['s','p'].includes(polarization) &&
    Number.isFinite(limit) && limit>=0 && limit<=1,'Expected R or T and a power ceiling')
  check(Array.isArray(range_deg) && range_deg.length===2 && range_deg.every(Number.isFinite)
    && range_deg[0]>=0 && range_deg[0]<range_deg[1] && range_deg[1]<90,'Expected 0 <= a < b < 90')
  check(Number.isInteger(max_depth) && max_depth>=0 && max_depth<=24 &&
    Number.isInteger(max_intervals) && max_intervals>=1 && max_intervals<=16384,
    'Invalid subdivision limits')
  check(Number.isFinite(w) && w>0,'Invalid wavelength')
  const {layers=[],back_layers=[]}=stack
  const {media,thickness:d,solve,bounds}=configure(stack)
  check(Array.isArray(wavelength_range_nm) && wavelength_range_nm.length===2 &&
    wavelength_range_nm.every(Number.isFinite) && wavelength_range_nm[0]>0 &&
    wavelength_range_nm[0]<=w && wavelength_range_nm[1]>=w,
    'Expected a positive wavelength interval containing the sample wavelength')
  const panel=wavelength_range_nm[0]===wavelength_range_nm[1] ? null :
    spectralPanel(media,wavelength_range_nm)
  const n=media.map(spec=>{
    const [v,k]=indexAt(spec,w)
    check(k===0 && v>=1e-3 && v<=1e3,'Require lossless indices in [0.001,1000]')
    return v
  })
  check(Array.isArray(scale_range) && scale_range.length===2 &&
    scale_range.every(Number.isFinite) && scale_range[0]>0 && scale_range[1]>=scale_range[0],
    'Expected positive ordered thickness scale endpoints')
  check((d.length+1)*max_intervals<=1e6,'Angular subdivision budget exceeded')
  let peak=null
  const cache=new Map(), intervals=[]
  function sample(angle_deg,scale) {
    const key=angle_deg+','+scale
    if (!cache.has(key)) {
      const scaled=layers.map(l=>({...l,thickness_nm:l.thickness_nm*scale}))
      const rear=back_layers.map(l=>({...l,thickness_nm:l.thickness_nm*scale}))
      const result=solve({...stack,layers:scaled,back_layers:rear,wavelength_nm:w,angle_deg,polarization})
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
    const [lo,hi]=panel ? panel(bounds,d,polarization,a,b,f,g) : bound(bounds,n,d,w,polarization,a,b,f,g)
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
  return {quantity,limit,wavelength_range_nm,scale_range,range_deg,wavelength_nm:w,polarization,peak,unresolved,
    status:peak.value>limit?'violation':unresolved?'unresolved':'bounded',
    evaluations:cache.size,intervals}
}
