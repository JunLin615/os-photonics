'use strict'
const configure=require('./stackdisk.cjs')
const indexAt=require('./materials.cjs').indexAt
const check=(ok,s)=>{ if (!ok) throw new RangeError(s) }
const pi=Math.PI

module.exports=function bandbound({stack,range_nm,angle_deg=0,polarization,
  receiver,method="reflection",tolerance=0.02,max_intervals=1024}) {
  check(Array.isArray(range_nm) && range_nm.length===2 && range_nm.every(Number.isFinite)
    && range_nm[0]>0 && range_nm[0]<range_nm[1],'Expected increasing wavelength range')
  check(['s','p'].includes(polarization) && Number.isFinite(angle_deg) && Math.abs(angle_deg)<90,
    'Invalid angle or polarization')
  check(Number.isInteger(max_intervals) && max_intervals>=1 && max_intervals<=16384 &&
    Number.isFinite(tolerance) && tolerance>0 && tolerance<=1,'Invalid budget or tolerance')
  const {media,thickness,solve,bounds}=configure(stack)
  check(method==='reflection'||method==='transmission','Unknown enclosure method')
  const direct=method==='transmission'
  if (direct) check(stack.substrate_thickness_nm===undefined,'Direct disks exclude a rear face')
  const enclose=direct && require('./transdisk.cjs')(media,thickness,angle_deg,polarization)
  check((thickness.length+1)*max_intervals<=1e6,'Band budget exceeded')
  const [start,end]=range_nm, span=end-start
  const knots=new Set(range_nm)
  for (const m of media) {
    check(direct || !m?.model,'Use constants or piecewise linear optical tables')
    indexAt(m,start)
    indexAt(m,end)
    for (const [w] of m?.samples??[]) if (w>start && w<end) knots.add(w)
  }
  // Optional source and detector have independent wavelength grids.
  // The weight in electrons/s/nm is cubic between adjacent union knots.
  function curve(record,ceiling) {
    const {source,rows}=record??{}
    check(typeof source==='string' && source.trim() && Array.isArray(rows) && rows.length>=2 &&
      rows.every((p,i)=>Array.isArray(p) && p.length===2 && p.every(Number.isFinite) &&
        p[0]>0 && p[1]>=0 && p[1]<=ceiling && (!i || p[0]>rows[i-1][0])) &&
      rows[0][0]<=start && rows.at(-1)[0]>=end,'Invalid or incomplete receiver curve')
    for (const [w] of rows) if (w>start && w<end) knots.add(w)
    return w=>{
      let i=0,j=rows.length-1
      while (j-i>1) {
        const m=Math.floor((i+j)/2)
        if (w<rows[m][0]) j=m
        else i=m
      }
      const t=(w-rows[i][0])/(rows[j][0]-rows[i][0])
      return (1-t)*rows[i][1]+t*rows[j][1]
    }
  }
  const active=receiver!==undefined
  const power=active && curve(receiver?.power_W_nm,Infinity)
  const qe=active && curve(receiver?.quantum_efficiency,1)
  function integrate(a,b,fn) {
    const h=(b-a)/2, mid=a+h
    return h*(fn(mid-h/Math.sqrt(3))+fn(mid+h/Math.sqrt(3)))
  }
  const rate=w=>power(w)*qe(w)*w*1e-9/(6.62607015e-34*299792458)
  const axis=[...knots].sort((a,b)=>a-b)
  check(axis.length-1<=max_intervals,'Include all material knots in the budget')
  const integrated=fn=>axis.slice(1).reduce((sum,b,i)=>sum+integrate(axis[i],b,fn),0)
  const incident_W=active ? integrated(power) : span
  const unfiltered_e_s=active ? integrated(rate) : span
  check([incident_W,unfiltered_e_s].every(v=>Number.isFinite(v) && v>0),
    'Expected finite positive power and unfiltered response')
  const cache=new Map()
  function at(w) {
    if (cache.has(w)) return cache.get(w)
    const n=media.map(m=>{
      const [v,k]=indexAt(m,w)
      check(direct || (k===0 && v>=0.001 && v<=1000),'Expected transparent indices')
      return v
    })
    const response=solve({...stack,wavelength_nm:w,angle_deg,polarization})
    check(Math.abs(response.balance_error)<1e-8,'Film balance error')
    const data={n,T:response.T}
    cache.set(w,data)
    return data
  }
  const sine=Math.abs(Math.sin(angle_deg*pi/180))
  function interval(a,b) {
    const left=at(a), right=at(b), mid=a+(b-a)/2
    const lo=left.n.map((v,i)=>Math.min(v,right.n[i]))
    const hi=left.n.map((v,i)=>Math.max(v,right.n[i]))
    const sx0=sine*lo[0], sx1=sine*hi[0]
    const q0=lo.map(v=>Math.sqrt((v-sx1)*(v+sx1)))
    const q1=hi.map(v=>Math.sqrt((v-sx0)*(v+sx0)))
    // Use extrema of n independently, even for two correlated tables.
    let min=0,max=1
    if (direct) {
      const limits=enclose(a,b)
      min=limits[0]
      max=limits[1]
    } else if (q0.every((q,j)=>q>1e-5*hi[j])) {
      const yl=lo.map((v,i)=>Math.log(polarization==='s'?q0[i]:v*v/q1[i]))
      const yh=hi.map((v,i)=>Math.log(polarization==='s'?q1[i]:v*v/q0[i]))
      const interfaces=lo.slice(1).map((_,i)=>[(yl[i]-yh[i+1])/2,(yh[i]-yl[i+1])/2])
      const phases=thickness.map((d,i)=>[4*pi*d*q0[i+1]/b,4*pi*d*q1[i+1]/a])
      const [r0,r1]=bounds(interfaces,phases)
      min=1-r1
      max=1-r0
    }
    const sample=at(mid).T
    check([left.T,right.T,sample].every(t=>t>=min-1e-9 && t<=max+1e-9),'Inconsistent band enclosure')
    return {range_nm:[a,b],min,max,sample,weight:active ? integrate(a,b,rate)/unfiltered_e_s : (b-a)/span}
  }
  let leaves=axis.slice(1).map((v,i)=>interval(axis[i],v))
  let lower,upper,midpoint
  for (;;) {
    const sum=key=>leaves.reduce((s,c)=>s+c.weight*c[key],0)
    lower=sum('min')
    upper=sum('max')
    midpoint=sum('sample')
    if (upper-lower<=tolerance || leaves.length===max_intervals) break
    const cost=r=>r.weight*(r.max-r.min)
    leaves.sort((a,b)=>cost(b)-cost(a))
    const count=Math.min(max_intervals-leaves.length,Math.ceil(leaves.length/2))
    const next=leaves.slice(count)
    for (const r of leaves.slice(0,count)) {
      const [a,b]=r.range_nm, mid=a+(b-a)/2
      if (!(a<mid && mid<b)) next.push(r)
      else next.push(interval(a,mid),interval(mid,b))
    }
    if (next.length===leaves.length) break
    leaves=next
  }
  leaves.sort((a,b)=>a.range_nm[0]-b.range_nm[0])
  const response=active ? {receiver,incident_W,unfiltered_e_s,
    transmitted_e_s:[lower*unfiltered_e_s,upper*unfiltered_e_s]} : {}
  return {...response,method,measure:active?'photoelectrons':'uniform_nm',
    angle_deg,polarization,range_nm,tolerance,mean_T:[lower,upper],
    midpoint_T:midpoint,evaluations:cache.size,intervals:leaves,
    status:upper-lower<=tolerance?'bounded':'unresolved'}
}
