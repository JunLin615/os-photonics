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

module.exports=function crossedlines({source,device,lines,rays,detector,compare_detector,receiver,stokes=[1,0,0,0],spectrum_W_nm,panels=1,atol_W}) {
  const {axis,na,analyzer}=receiver??{}
  check(typeof source==='string' && source.trim() && device && unit(axis) && axis[2]!==0 &&
    (analyzer===undefined || unit(analyzer) && Math.abs(dot(axis,analyzer))<1e-12),
    'Require provenance, fixed receiver direction and optional transverse unit analyzer')
  const side=axis[2]>0?'T':'R',index=(side==='T'?device.substrate_n:device.incident_n)??1
  const continuous=spectrum_W_nm!==undefined
  const joint=rays!==undefined
  check(compare_detector===undefined || detector!==undefined,'Receiver audit needs detector calibration')
  check(!continuous || detector===undefined,'Detector calibration requires discrete samples')
  if (joint) {
    check(!continuous && lines===undefined && Array.isArray(rays) && rays.length>0 && rays.length<=32 &&
      rays.every(r=>r && Object.keys(r).every(k=>
        ['wavelength_nm','incident_W','angle_deg','azimuth_deg','stokes'].includes(k)) &&
        [r.wavelength_nm,r.incident_W].every(x=>Number.isFinite(x)&&x>0)),
      'Use 1..32 independent rays with positive wavelength_nm and incident_W instead of lines or spectrum_W_nm')
  } else check(continuous?lines===undefined:Array.isArray(lines) && lines.length>0 && lines.length<=32 &&
    lines.every((r,i)=>Array.isArray(r) && r.length===2 && r.every(x=>Number.isFinite(x)&&x>0) &&
      (!i || r[0]>lines[i-1][0])),'Use increasing [vacuum wavelength nm, incident W] lines')
  check([undefined,'crossed'].includes(device.task) &&
    ['nearfield','beam','coherent','receiver','stokes','static_cell','wavelength_nm',
      'longitudinal_harmonics','staggered_grid'].every(k=>device[k]===undefined),
    'Supply only a crossed plane-wave device')
  const profiles=device.layers===undefined?[device]:device.layers
  const h=device.harmonics??1
  check(Array.isArray(profiles) && profiles.length>0 && profiles.every(p=>Array.isArray(p?.indices) &&
    p.indices.every(row=>Array.isArray(row))) && (continuous?1:joint?rays.length:lines.length)*profiles.length*(2*h+1)**6<=150000,
    'Require pixel layers within the line and harmonic budget')
  check(Array.isArray(stokes) && stokes.length===4 && stokes.every(Number.isFinite),
    'Expected a unit Stokes vector')
  const {angle_deg:defaultAngle=0,azimuth_deg:defaultAzimuth=0}=device
  function sample(w,incident_W,ray={}) {
    const {angle_deg=defaultAngle,azimuth_deg=defaultAzimuth,stokes:polarization=stokes}=ray
    const profile={...device,angle_deg,azimuth_deg}
    check(Array.isArray(polarization),'Expected a Stokes vector for each ray')
    const [,Q,U,V]=polarization
    const layers=profiles.map(p=>({...p,indices:p.indices.map(row=>row.map(n=>indexAt(n,w)))}))
    const material=device.layers===undefined?layers[0]:{...device,layers}
    const result=crossed({...material,angle_deg,azimuth_deg,wavelength_nm:w,
      receiver:{axis,na,stokes:polarization}})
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
      ...(joint?{angle_deg,azimuth_deg,stokes:polarization,incident:result.incident,
        events:events(profile,axis,na,index)}:{}),
      missed_W:incident_W*r.missed,blocked_W:collected_W-detected_W,
      min_edge_distance_rad:r.min_edge_distance_rad}
  }
  if (continuous) return integrate({source,device,receiver,stokes,side,axis,na,index,h,profiles,
    spectrum_W_nm,panels,atol_W,sample})
  const by_line=joint?rays.map(r=>sample(r.wavelength_nm,r.incident_W,r)):lines.map(([w,p])=>sample(w,p))
  const totals={}
  for (const key of ['incident_W','collected_W','detected_W','missed_W','blocked_W']) {
    totals[key]=by_line.reduce((s,r)=>s+r[key],0)
    check(Number.isFinite(totals[key]),'Unresolved power scale')
  }
  const output={source,device,receiver,side,stokes,...totals,
    ...(joint?{rays,by_ray:by_line}:{lines,by_line,events:events(device,axis,na,index)}),
    warnings:[joint?'independent_rays_only':'discrete_lines_only','harmonic_refinement_required']}
  if (detector!==undefined) output.detector=photocount(detector,by_line)
  if (compare_detector!==undefined) {
    const {harmonics,atol_e_s,minimum_e_s}=compare_detector??{}
    check(h===1 && harmonics===2 && Number.isFinite(atol_e_s) && atol_e_s>0 &&
      (minimum_e_s===undefined || Number.isFinite(minimum_e_s) && minimum_e_s>=0) &&
      Object.keys(compare_detector).every(k=>['harmonics','atol_e_s','minimum_e_s'].includes(k)) &&
      by_line.length*profiles.length*(3**6+5**6)<=150000,
      'Compare H=1 to 2 within budget with positive atol_e_s and optional nonnegative minimum_e_s')
    const high=crossedlines({source,device:{...device,harmonics},lines,rays,detector,receiver,stokes})
    output.refinement=audit(output,high,compare_detector)
  }
  return output
}

// Embedded Gauss 3 / Kronrod 7, open at both ends. Under the cubic
// wavelength map both rules integrate a linear density exactly.
const x=[-.9604912687080203,-.7745966692414834,-.43424374934680256,0,
  .43424374934680256,.7745966692414834,.9604912687080203]
const fine=[.10465622602646726,.26848808986833344,.4013974147759622,
  .45091653865847414,.4013974147759622,.26848808986833344,.10465622602646726]
const coarse=[0,5/9,0,8/9,0,5/9,0]
const keys=['incident_W','collected_W','detected_W','missed_W','blocked_W']
function blank() {
  return {incident_W:0,collected_W:0,detected_W:0,missed_W:0,blocked_W:0}
}
function accumulate(out,v,weight) {
  for (const k of keys) out[k]+=v[k]*weight
}
function integrate({source,device,receiver,stokes,side,axis,na,index,h,profiles,
  spectrum_W_nm:curve,panels,atol_W,sample}) {
  check(Array.isArray(curve) && curve.length>=2 && curve.length<=64 &&
    curve.every((p,j)=>Array.isArray(p) && p.length===2 && p.every(Number.isFinite) &&
      p[0]>0 && p[1]>=0 && (!j || curve[j-1][0]<p[0])) &&
    Number.isInteger(panels) && panels>=1 && panels<=8 &&
    Number.isFinite(atol_W) && atol_W>0,'Use [nm,W/nm] density knots, 1..8 panels and positive atol_W')
  const start=curve[0][0],end=curve.at(-1)[0]
  const {period_nm:px,period_y_nm:py=px,angle_deg:a=0,azimuth_deg:phi=0,
    incident_n:ni=1,substrate_n:ns=1}=device
  const k=ni*Math.sin(a*pi/180),az=(phi%360)*pi/180
  check(Number.isInteger(h) && h>=1 && h<=4 &&
    Math.min((h+1)*start/px-Math.abs(k*Math.cos(az)),
      (h+1)*start/py-Math.abs(k*Math.sin(az)))>Math.max(ni,ns)+1e-12,
    'Increase harmonic coverage over the complete band')
  const selected=events(device,axis,na,index)
  const other=events(device,[0,0,1],0,side==='T'?ni:ns)
  const edges=new Set(curve.map(p=>p[0]))
  function split(w) { if (w>start && w<end) edges.add(w) }
  for (const profile of profiles) for (const n of profile.indices.flat()) {
    indexAt(n,start)
    indexAt(n,end)
    if (n?.samples) n.samples.forEach(([w])=>split(w))
  }
  // Keep exact source and material knots. Snap only geometric roots
  // that coincide within roundoff, e.g. equal cutoffs on both ports.
  function event(w) {
    if (w>start && w<end && ![...edges].some(v=>Math.abs(v-w)<=64*Number.EPSILON*w)) split(w)
  }
  for (const o of [...selected,...other]) o.open_nm.forEach(event)
  for (const o of selected) o.aperture_nm.forEach(event)
  const bounds_nm=[...edges].sort((a,b)=>a-b)
  const count=(bounds_nm.length-1)*panels*7
  check(count*profiles.length*(2*h+1)**6<=150000,'Reduce spectral or harmonic budget')
  const total=blank(), segments=[], orders=new Map(), changes=blank()
  for (let i=1;i<bounds_nm.length;i++) {
    const lo=bounds_nm[i-1],hi=bounds_nm[i],span=hi-lo
    const j=curve.findIndex(([w])=>w>=hi)
    const [w0,p0]=curve[j-1],[w1,p1]=curve[j]
    const density=w=>((w1-w)*p0+(w-w0)*p1)/(w1-w0)
    const exact=span*(density(lo)+density(hi))/2
    const sum=blank(),embedded=blank(),part=new Map()
    for (let m=0;m<panels;m++) for (let t=0;t<x.length;t++) {
      const u=(m+(x[t]+1)/2)/panels,w=lo+span*u*u*(3-2*u)
      check(w>lo && w<hi,'Unresolved spectral events')
      const mass=span*3*u*(1-u)*density(w)/panels
      const row=sample(w,1)
      accumulate(sum,row,mass*fine[t])
      accumulate(embedded,row,mass*coarse[t])
      for (const o of row.orders) {
        const key=o.m+','+o.n
        if (!part.has(key)) part.set(key,{accepted:o.accepted,detected:0,embedded:0})
        const z=part.get(key)
        check(z.accepted===o.accepted,'Unresolved aperture event')
        z.detected+=mass*fine[t]*o.detected_W
        z.embedded+=mass*coarse[t]*o.detected_W
        if (!orders.has(key)) orders.set(key,{m:o.m,n:o.n,open_incident_W:0,accepted_incident_W:0,
          power_W:0,collected_W:0,detected_W:0,detected_change_W:0})
        const output=orders.get(key)
        for (const name of ['power_W','collected_W','detected_W']) output[name]+=o[name]*mass*fine[t]
      }
    }
    for (const [key,z] of part) {
      const output=orders.get(key)
      output.open_incident_W+=exact
      if (z.accepted) output.accepted_incident_W+=exact
      output.detected_change_W+=Math.abs(z.detected-z.embedded)
    }
    accumulate(total,sum,1)
    for (const name of keys) changes[name]+=Math.abs(sum[name]-embedded[name])
    check(Math.abs(sum.incident_W-exact)<=1e-10*exact,'Unresolved line integral')
    segments.push({range_nm:[lo,hi],...sum,detected_change_W:Math.abs(sum.detected_W-embedded.detected_W)})
  }
  const output=[...orders.values()]
  const detector_error_W=Math.max(changes.detected_W,output.reduce((s,o)=>s+o.detected_change_W,0))
  const error_W=Math.max(...Object.values(changes),detector_error_W)
  check(total.incident_W>0 && [...Object.values(total),error_W].every(Number.isFinite),'Invalid spectral integral')
  return {source,device,receiver,stokes,side,spectrum_W_nm:curve,panels,atol_W,...total,
    orders:output,events:selected,bounds_nm,segments,evaluations:count,changes,error_W,
    detector_error_W,detector_status:detector_error_W<=atol_W?'sampled':'unresolved',
    quadrature_status:error_W<=atol_W?'sampled':'unresolved',warnings:['harmonic_refinement_required']}
}

// Convert post-analyzer power at each vacuum wavelength independently.
// A gap in calibration is not a dark detector. Keep the unmeasured
// contribution bounded by the incident photon rate for a passive sensor
// with at most one primary electron per photon.
function photocount(spec,rows) {
  const {source,qe_bands:bands}=spec??{}
  check(typeof source==='string' && source.trim() &&
    Object.keys(spec).every(k=>['source','qe_bands'].includes(k)) &&
    Array.isArray(bands) && bands.length>0 && bands.length<=32 &&
    bands.every((band,i)=>Array.isArray(band) && band.length>=2 && band.length<=1024 &&
      band.every((r,j)=>Array.isArray(r) && r.length===3 && r.every(Number.isFinite) &&
        r[0]>0 && r[1]>=0 && r[1]<=r[2] && r[2]<=1 && (!j || r[0]>band[j-1][0])) &&
      (!i || band[0][0]>bands[i-1].at(-1)[0])),
    'Supply detector source and disjoint increasing bands of [nm, lower QE, upper QE]')
  const hc=6.62607015e-34*299792458
  let uncovered_W=0,photons_s=0
  const bounds_e_s=[0,0]
  for (const row of rows) {
    const {wavelength_nm:w,detected_W:p}=row
    check(p>=-1e-12*row.incident_W,'Negative detector power')
    const rate=Math.max(0,p)*(w*1e-9)/hc
    const i=bands.findIndex(b=>w>=b[0][0] && w<=b.at(-1)[0])
    let qe=[0,1],weights
    if (i<0) {
      uncovered_W+=Math.max(0,p)
      weights=[[w,1]]
    } else {
      const band=bands[i],j=band.findIndex(r=>r[0]>=w)
      const hi=band[j],lo=hi[0]===w?hi:band[j-1]
      const t=hi===lo?0:(w-lo[0])/(hi[0]-lo[0])
      qe=[1,2].map(k=>(1-t)*lo[k]+t*hi[k])
      weights=hi===lo?[[w,1]]:[[lo[0],1-t],[hi[0],t]]
    }
    photons_s+=rate
    const bounds=qe.map(v=>v*rate)
    bounds.forEach((v,k)=>{bounds_e_s[k]+=v})
    row.detector={band_index:i<0?null:i,qe,weights,photons_s:rate,bounds_e_s:bounds}
  }
  check([uncovered_W,photons_s,...bounds_e_s].every(Number.isFinite),'Unresolved detector rate')
  return {source,qe_bands:bands,photons_s,bounds_e_s,uncovered_W,
    status:uncovered_W>0?'incomplete':'covered',warnings:['single_electron_limit','qe_only']}
}

// Compare both Fourier supports with one common detector. The difference
// is linear in the unknown knot efficiencies. Aggregate signed photon-rate
// coefficients before maximizing. In a calibration gap, repeated samples
// at exactly the same wavelength still share one unknown efficiency.
function audit(low,high,{harmonics,atol_e_s,minimum_e_s}) {
  const lower=low.by_ray??low.by_line,upper=high.by_ray??high.by_line
  const terms=new Map()
  const changes=upper.map((r,i)=>{
    const old=lower[i]
    check(r.wavelength_nm===old.wavelength_nm && r.orders.length===old.orders.length &&
      r.orders.every(o=>old.orders.some(p=>o.m===p.m && o.n===p.n && o.accepted===p.accepted)),
      'Cannot compare inconsistent order masks')
    const photons_s=r.detector.photons_s-old.detector.photons_s
    for (const [w,weight] of r.detector.weights) {
      if (!terms.has(w)) {
        const b=r.detector.band_index
        const qe=b===null?[0,1]:high.detector.qe_bands[b].find(k=>k[0]===w).slice(1)
        terms.set(w,{wavelength_nm:w,qe,photons_s:0})
      }
      terms.get(w).photons_s+=weight*photons_s
    }
    return {wavelength_nm:r.wavelength_nm,detected_W:r.detected_W-old.detected_W,photons_s}
  })
  const coefficients=Array.from(terms.values()).sort((a,b)=>a.wavelength_nm-b.wavelength_nm)
  const delta_bounds_e_s=[0,1].map(end=>coefficients.reduce((z,{photons_s,qe})=>
    z+photons_s*qe[photons_s<0?1-end:end],0))
  const worst_e_s=Math.max(...delta_bounds_e_s.map(Math.abs))
  check(Number.isFinite(worst_e_s),'Unresolved harmonic rate comparison')
  const decision=([lo,hi])=>minimum_e_s===undefined?null:
    lo>=minimum_e_s?'meets':hi<minimum_e_s?'below':'indeterminate'
  const coarse=decision(low.detector.bounds_e_s),fine=decision(high.detector.bounds_e_s)
  return {harmonics,atol_e_s,minimum_e_s,coarse,fine,changes,coefficients,
    detected_W:high.detected_W,delta_W:high.detected_W-low.detected_W,
    absolute_sum_W:changes.reduce((v,r)=>v+Math.abs(r.detected_W),0),
    detector:high.detector,delta_bounds_e_s,worst_e_s,
    status:worst_e_s<=atol_e_s && coarse===fine && coarse!=='indeterminate'?'within_tolerance':'unresolved',
    warnings:['shared_piecewise_linear_qe','two_harmonic_supports_only']}
}
