'use strict'
const crossed=require('./crossed.cjs')
const {indexAt}=require('./materials.cjs')
const pi=Math.PI
function check(ok,message) { if (!ok) throw new RangeError(message) }
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)
const unit=a=>Array.isArray(a) && a.length===3 && a.every(Number.isFinite) &&
  Math.abs(Math.hypot(...a)-1)<1e-12

// Along a reciprocal vector the orthogonal momentum v stays fixed.
// Solve the pupil plane intersection on the outgoing semicircle.
function events(device,axis,na,index) {
  const {angle_deg:a=0,azimuth_deg:phi=0,period_nm:px,period_y_nm:py=px,
    harmonics:H=1,incident_n:ni=1}=device
  const k=ni*Math.sin(a*pi/180),s=k*Math.sin((phi%360)*pi/180),c=k*Math.cos((phi%360)*pi/180)
  const output=[]
  for (let m=-H;m<=H;m++) for (let n=-H;n<=H;n++) {
    const g=Math.hypot(m/px,n/py)
    if (!g) continue
    const x=m/px/g,y=n/py/g,u=c*x+s*y,v=s*x-c*y
    const r2=index*index-v*v
    if (!(r2>0)) continue
    const r=Math.sqrt(r2)
    const lo=Math.max(0,(-r-u)/g),hi=(r-u)/g
    if (!(hi>lo)) continue
    const h=axis[0]*x+axis[1]*y,b=axis[1]*x-axis[0]*y,z=Math.abs(axis[2])
    const t=Math.sqrt(index*index-na*na)-b*v
    const denominator=h*h+z*z,disc=denominator*r2-t*t
    const aperture_nm=[]
    if (disc>=0) for (const sign of [-1,1]) {
      const along=(h*t+sign*z*Math.sqrt(disc))/denominator
      const w=(along-u)/g
      if (w>lo && w<hi && t-h*along>=0 && !aperture_nm.includes(w)) aperture_nm.push(w)
    }
    check(Number.isFinite(hi),'Unresolved order threshold')
    output.push({m,n,open_nm:[lo,hi],aperture_nm})
  }
  return output
}

module.exports=function crossedlines({source,device,lines,receiver,stokes=[1,0,0,0]}) {
  const {axis,na,analyzer}=receiver??{}
  check(typeof source==='string' && source.trim() && device && unit(axis) && axis[2]!==0 &&
    (analyzer===undefined || unit(analyzer) && Math.abs(dot(axis,analyzer))<1e-12),
    'Require provenance, fixed receiver direction and optional transverse unit analyzer')
  const side=axis[2]>0?'T':'R',index=(side==='T'?device.substrate_n:device.incident_n)??1
  check(Array.isArray(lines) && lines.length>0 && lines.length<=32 &&
    lines.every((r,i)=>Array.isArray(r) && r.length===2 && r.every(x=>Number.isFinite(x)&&x>0) &&
      (!i || r[0]>lines[i-1][0])),'Use increasing [vacuum wavelength nm, incident W] lines')
  check([undefined,'crossed'].includes(device.task) &&
    ['nearfield','beam','coherent','receiver','stokes','static_cell','wavelength_nm',
      'longitudinal_harmonics','staggered_grid'].every(k=>device[k]===undefined),
    'Supply only a crossed plane-wave device')
  const profiles=device.layers===undefined?[device]:device.layers
  const h=device.harmonics??1
  check(Array.isArray(profiles) && profiles.every(p=>Array.isArray(p?.indices) &&
    p.indices.every(row=>Array.isArray(row))) && lines.length*profiles.length*(2*h+1)**6<=150000,
    'Require pixel layers within the line and harmonic budget')
  check(Array.isArray(stokes) && stokes.length===4 && stokes.every(Number.isFinite),
    'Expected a unit Stokes vector')
  const [,Q,U,V]=stokes
  const by_line=lines.map(([w,incident_W])=>{
    const layers=profiles.map(p=>({...p,indices:p.indices.map(row=>row.map(n=>indexAt(n,w)))}))
    const material=device.layers===undefined?layers[0]:{...device,layers}
    const result=crossed({...material,wavelength_nm:w,receiver:{axis,na,stokes}})
    const r=result.receiver
    const orders=r.orders.map(o=>{
      const power_W=incident_W*o.power, collected_W=o.accepted?power_W:0
      let detected_W=collected_W
      if (analyzer && o.accepted) {
        const mode=result.orders.find(v=>v.side===side && v.m===o.m && v.n===o.n)
        const k=mode.direction
        // Parallel transport the lab analyzer back onto this ray.
        const t=dot(k,analyzer)/(1+dot(axis,k))
        const e=analyzer.map((x,i)=>x-t*(k[i]+axis[i]))
        const a=dot(e,mode.p_axis),b=dot(e,mode.s_axis)
        const [p,s]=[0,1].map(j=>mode.jones[0][j].map((x,i)=>a*x+b*mode.jones[1][j][i]))
        detected_W=incident_W*(((1+Q)*dot(p,p)+(1-Q)*dot(s,s))/2+
          U*dot(p,s)-V*(p[0]*s[1]-p[1]*s[0]))
      }
      check(detected_W>=-1e-12*incident_W && detected_W<=collected_W+1e-12*incident_W,
        'Unresolved analyzer power')
      return {m:o.m,n:o.n,accepted:o.accepted,margin_rad:o.margin_rad,power_W,collected_W,detected_W}
    })
    const collected_W=incident_W*r.collected, detected_W=orders.reduce((s,o)=>s+o.detected_W,0)
    return {wavelength_nm:w,incident_W,orders,collected_W,detected_W,
      missed_W:incident_W*r.missed,blocked_W:collected_W-detected_W,
      min_edge_distance_rad:r.min_edge_distance_rad}
  })
  const totals={}
  for (const key of ['incident_W','collected_W','detected_W','missed_W','blocked_W']) {
    totals[key]=by_line.reduce((s,r)=>s+r[key],0)
    check(Number.isFinite(totals[key]),'Unresolved power scale')
  }
  return {source,device,lines,receiver,side,stokes,...totals,by_line,
    events:events(device,axis,na,index),warnings:['discrete_lines_only','harmonic_refinement_required']}
}
