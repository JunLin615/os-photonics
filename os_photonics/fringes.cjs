"use strict"
const piston=require("./piston.cjs")
const phasefit=require("./phasefit.cjs")
const label=x=>typeof x==="string"&&x.trim()
const turns=2*Math.PI
const ok=(x,m)=>{if(!x)throw Error(m)}
// Each list is sorted and disjoint. Keep contacts at either boundary.
function intersect(a,b){
  const out=[]
  for(let i=0,j=0;i<a.length&&j<b.length;){
    const l=Math.max(a[i][0],b[j][0]),h=Math.min(a[i][1],b[j][1])
    if(l<=h)out.push([l,h])
    if(a[i][1]<b[j][1])i++;else j++
  }
  return out
}

module.exports=function fringes({source,frame,positive,range_nm,stationary,channels,shared_clock,wavelength_scales}){
  ok(label(source)&&label(frame)&&positive==="away"&&Array.isArray(range_nm)&&
    range_nm.length===2&&range_nm.every(Number.isFinite)&&range_nm[1]>=range_nm[0]&&
    Array.isArray(channels)&&channels.length>0&&channels.length<=16,
    "Supply a fixed physical interval, signed plane and spectral channels")
  const [lo,hi]=range_nm
  if(wavelength_scales!==undefined){
    ok(shared_clock===undefined&&Array.isArray(wavelength_scales)&&wavelength_scales.length>0&&
      channels.every(c=>c.motion===undefined&&c.counting===undefined&&
        c.frames.every(f=>f.motion===undefined&&f.modulation===undefined)),
      "Use wavelength groups only with calibrated static power frames")
    return scaled({source,frame,positive,stationary,range_nm,channels},wavelength_scales)
  }
  let risk=0
  for(const c of channels)if(c.counting!==undefined){
    ok(c.counting?.wavelength_nm===c.wavelength_nm&&Number.isFinite(c.counting.alpha)&&
      c.counting.alpha>=1e-12&&c.counting.alpha<1,"Use the same counting wavelength and a valid alpha")
    risk+=c.counting.alpha
    for(const f of c.frames){
      const m=f.motion??c.motion
      if(!m)continue
      const [l,h]=m.window_s
      ok(Math.abs(f.seconds-(h-l))<=1e-10*f.seconds&&!f.motion?.gate,
        "Counting needs actual shutter duration and no frame-dependent gate")
    }
  }
  ok(risk<1,"Allocate a total counting risk below one")
  const budget=risk?{counting_union_alpha:risk}:{}
  if(shared_clock!==undefined)
    return {...joint({source,frame,positive,range_nm,stationary},channels,shared_clock),...budget}
  let regions=[range_nm],used=0
  const reports=[],ids=new Set()
  for(const c of channels){
    const {id,wavelength_nm:w,zero_rad,zero_error_rad,calibration,frames,cross_limit_W,motion}=c
    let z=zero_rad,e=zero_error_rad
    ok(label(id)&&!ids.has(id)&&label(calibration)&&Number.isFinite(w)&&w>0&&
      Number.isFinite(z)&&Math.abs(z)<1e5&&Number.isFinite(e)&&e>=0&&
      Object.keys(c).every(k=>["id","wavelength_nm","zero_rad","zero_error_rad",
        "calibration","frames","cross_limit_W","motion","offset_drift","counting"].includes(k)),
      "Supply calibrated phases at fixed vacuum wavelengths")
    ids.add(id)
    const p=w/2
    ok(Math.max(Math.abs(lo),Math.abs(hi))/p<1e8&&(hi-lo)/p<=4096,
      "Narrow the physical interval or move the phase origin")
    let readings=frames,reason,steps
    if(frames.some(f=>f.motion!==undefined)){
      ok(motion===undefined&&frames.length<=48,"Use channel or frame motion exclusively")
      steps=[]
      readings=frames.map(f=>{
        const m=f.motion
        ok(m?.frame===frame&&f.modulation===undefined&&Object.keys(m).every(k=>
          ["source","clock","frame","positive","history_s_nm","interpolation","window_s",
           "motion_bound","gate"].includes(k)),"Supply a synchronized motion history for each step")
        const out=piston({...m,wavelength_nm:w,rate_e_s:1,theta_rad:0})
        if(out.status==="unresolved"){reason=out.reason;return f}
        const peak=m.history_s_nm.reduce((a,p)=>Math.max(a,Math.abs(p[1])),0)
        const modulation={source:m.source,phasor:(out.nominal??out).coherence,
          radius:(out.coherence_radius??0)+1e-10+64*Number.EPSILON*peak*4*Math.PI/w}
        steps.push(modulation)
        return {...f,modulation}
      })
    }else ok(!motion||frames.every(f=>f.modulation===undefined),"Avoid duplicate phase correction")
    if(reason){reports.push({id,period_nm:p,used:false,reason});continue}
    const fit=phasefit({source,stationary,frames:readings,cross_limit_W,offset_drift:c.offset_drift,counting:c.counting})
    const row={id,fit,period_nm:p,...(steps?{steps}:{})}
    reports.push(row)
    if(motion!==undefined){
      ok(motion?.repeated===true&&motion.frame===frame&&
        Object.keys(motion).every(k=>["repeated","source","clock","frame","positive",
          "history_s_nm","interpolation","window_s","motion_bound","clock_offset","gate"].includes(k)),
        "Require the same relative motion and exposure for every step")
      // Auxiliary unit rate. Only the complex time average is used.
      const result=piston({...motion,theta_rad:0,rate_e_s:1,wavelength_nm:w})
      if(result.status==="unresolved"){
        row.used=false
        row.reason=result.reason
        continue
      }
      const coherence=(result.nominal??result).coherence
      const peak=motion.history_s_nm.reduce((m,p)=>Math.max(m,Math.abs(p[1])),0)
      let r=(result.coherence_radius??0)+1e-10+64*Number.EPSILON*peak*4*Math.PI/w
      const mag=Math.hypot(...coherence)
      // With a common but uncertain exposure clock, bound the real
      // and imaginary components of C independently. Preserve the
      // nominal reference and enclose the corners in a disk.
      if(motion.clock_offset!==undefined){
        const quadrature=piston({...motion,theta_rad:-Math.PI/2,rate_e_s:1,wavelength_nm:w})
        if(quadrature.status==="unresolved"){
          row.used=false
          row.reason=quadrature.reason
          continue
        }
        const box=[result,quadrature].map(v=>v.fractions[0].map(p=>2*p-1))
        const errors=box.map(([a,b],i)=>Math.max(Math.abs(a-coherence[i]),Math.abs(b-coherence[i])))
        r+=Math.hypot(...errors)
        row.clock_box=box
      }
      row.motion={coherence,radius:r}
      if(result.coherence_box){
        // Bound the argument by corner rays in a common open half plane.
        // Rotation by the nominal phase avoids the negative-real branch cut.
        const pad=1e-10+64*Number.EPSILON*peak*4*Math.PI/w
        const [u,v]=result.coherence_box.map(([a,b])=>[a-pad,b+pad])
        const [x,y]=coherence
        const angles=[]
        for(const a of u)for(const b of v){
          const dot=x*a+y*b
          if(dot>0)angles.push(Math.atan2(x*b-y*a,dot))
        }
        if(angles.length!==4){
          row.used=false
          row.reason="motion_phase_unresolved"
          continue
        }
        const l=Math.min(...angles),h=Math.max(...angles)
        row.motion.coherence_box=[u,v]
        z+=Math.atan2(y,x)+(l+h)/2
        e+=(h-l)/2
      }else if(mag<=r){
        row.used=false
        row.reason="motion_phase_unresolved"
        continue
      }else{
        // Tangent angle of the displacement-averaged phasor disk.
        z+=Math.atan2(coherence[1],coherence[0])
        e+=Math.asin(r/mag)
      }
    }
    if(!fit.phase_rad||fit.phase_rad[1]-fit.phase_rad[0]+2*e>=turns){
      row.used=false
      continue
    }
    // Work in cycles. Zero-phase errors may correlate between channels,
    // so independent expansion is an outer cover.
    const a=(fit.phase_rad[0]-z-e)/turns,b=(fit.phase_rad[1]-z+e)/turns
    const pad=64*Number.EPSILON*(1+Math.abs(a)+Math.abs(b)+Math.max(Math.abs(lo),Math.abs(hi))/p)
    if(b-a+2*pad>=1){row.used=false;continue}
    const bands=[]
    for(let k=Math.ceil(lo/p-b-pad);k<=Math.floor(hi/p-a+pad);k++)
      bands.push([(a+k-pad)*p,(b+k+pad)*p])
    regions=intersect(regions,bands)
    row.used=true
    row.orders=bands.length
    used++
  }
  const status=!used?"unresolved":!regions.length?"excluded":
    used<channels.length?"partial":"outer_only"
  return {status,reports,regions_nm:regions,...budget}
}

// One common baseline and time offset, known linear ramps.
// Within an order each observation is a strip in (z,dt).
function joint(base,channels,shared_clock){
  const {source,clock,range_s}=shared_clock??{}
  ok(label(source)&&label(clock)&&Array.isArray(range_s)&&range_s.length===2&&
    range_s.every(Number.isFinite)&&range_s[0]<=0&&range_s[1]>=0&&
    Object.keys(shared_clock).every(k=>["source","clock","range_s"].includes(k))&&
    new Set(channels.map(c=>c.id)).size===channels.length,"Require one shared clock and unique channel ids")
  const [a,b]=range_s,[l,h]=base.range_nm
  let polygons=[[[l,a],[h,a],[h,b],[l,b]]],used=0
  const reports=[]
  const clip=require("./clip.cjs")
  for(const channel of channels){
    const {motion:m,id}=channel
    ok(m?.clock===clock&&m.interpolation==="linear"&&m.repeated===true&&m.frame===base.frame&&
       m.gate===undefined&&m.clock_offset===undefined&&m.motion_bound===undefined&&Array.isArray(m.history_s_nm)&&
       m.history_s_nm.length===2&&m.history_s_nm.every(r=>Array.isArray(r)&&r.length===2&&
         r.every(Number.isFinite))&&Array.isArray(m.window_s)&&m.window_s.length===2&&
       m.window_s.every(Number.isFinite)&&m.window_s[0]<m.window_s[1],
       "Shared clock requires a repeated two-sample linear ramp per channel")
    const [[x,u],[y,v]]=m.history_s_nm
    const speed=(v-u)/(y-x)
    ok(Number.isFinite(speed)&&Number.isFinite(y-x)&&y>x,"Invalid signed ramp")
    if(m.window_s[0]+a<x||m.window_s[1]+b>y){
      reports.push({id,used:false,reason:"clock_coverage"})
      continue
    }
    const {ramp_error,...nominal}=m
    const duration=m.window_s[1]-m.window_s[0],mid=m.window_s[0]+duration/2
    let dv=0,dr=0,pivot=mid
    if(ramp_error!==undefined){
      const e=ramp_error
      ok(label(e?.source)&&Number.isFinite(e.velocity_nm_s)&&e.velocity_nm_s>=0&&
        Number.isFinite(e.position_nm)&&e.position_nm>=0&&Number.isFinite(e.pivot_s)&&
        e.pivot_s>=x&&e.pivot_s<=y&&Object.keys(e).every(k=>
          ["source","velocity_nm_s","position_nm","pivot_s"].includes(k)),"Invalid ramp uncertainty")
      dv=e.velocity_nm_s
      dr=e.position_nm
      pivot=e.pivot_s
    }
    const turn=pivot-mid
    const uncertainty=t=>dr+dv*Math.abs(t-turn)
    const extent=[speed*a,speed*b],wide=Math.max(uncertainty(a),uncertainty(b))
    const span=[l+Math.min(...extent)-wide,h+Math.max(...extent)+wide]
    const fit=module.exports({...base,channels:[{...channel,motion:nominal}],range_nm:span})
    if(dv){
      // A ramp has real fringe factor sinc(pi * v duration / (lambda/2)).
      // A possible nonzero integer in that argument precludes fixed sign.
      const factor=2*duration/channel.wavelength_nm
      const low=Math.max(0,Math.abs(speed)-dv)*factor
      const high=(Math.abs(speed)+dv)*factor
      const margin=1e-12*(1+high)
      if(Math.max(1,Math.ceil(low-margin))<=high+margin){
        reports.push({id,used:false,reason:"possible_visibility_null",ramp_error})
        continue
      }
    }
    reports.push({...fit.reports[0],velocity_nm_s:speed,ramp_error,effective_nm:fit.regions_nm})
    if(fit.status==="unresolved")continue
    used++
    const pad=1e-10+128*Number.EPSILON*(Math.abs(l)+Math.abs(h)+Math.abs(speed)*(b-a))
    const project=([z,t])=>z+speed*t
    const next=[]
    ok(polygons.length*fit.regions_nm.length<=200000,"Narrow the joint order budget")
    for(const polygon of polygons)for(const [low,high] of fit.regions_nm){
      // The slope error multiplies the *actual* midpoint minus its
      // calibration pivot. Clip each side of that kink independently.
      const pieces=dv&&a<turn&&turn<b?
        [clip(polygon,x=>x[1]-turn),clip(polygon,x=>turn-x[1])]:[polygon]
      for(const piece of pieces){
        const p=clip(clip(piece,x=>low-project(x)-uncertainty(x[1])-pad),
          x=>project(x)-high-uncertainty(x[1])-pad)
        if(p.length)next.push(p)
      }
    }
    ok(next.length<=8192,"Too many joint order regions")
    polygons=next
  }
  function projection(index){
    const out=[]
    const intervals=polygons.map(p=>{
      const values=p.map(v=>v[index])
      return [Math.min(...values),Math.max(...values)]
    }).sort((a,b)=>a[0]-b[0])
    for(const [l,h] of intervals){
      const prev=out.at(-1)
      if(prev&&prev[1]>=l)prev[1]=Math.max(prev[1],h)
      else out.push([l,h])
    }
    return out
  }
  const status=!used?"unresolved":!polygons.length?"excluded":used<channels.length?"partial":"outer_only"
  return {status,shared_clock,reports,regions_nm:projection(0),offsets_s:projection(1),polygons_nm_s:polygons}
}

// A group shares a dimensionless wavelength calibration multiplier s.
// Intersect orders in z/s before projecting to physical displacement.
function scaled(base,groups){
  const pending=new Map(base.channels.map(c=>[c.id,c]))
  ok(pending.size===base.channels.length,"Require unique channel ids")
  const [l,h]=base.range_nm
  let regions=[base.range_nm],used=0
  const reports=[],scales=[]
  for(const {source,ids,range} of groups){
    ok(label(source)&&Array.isArray(ids)&&ids.length>0&&Array.isArray(range)&&
      range.length===2&&range.every(Number.isFinite)&&range[0]>0&&range[0]<=range[1],
      "Supply positive wavelength scale bounds and a source for each group")
    const channels=ids.map(id=>{
      const c=pending.get(id)
      ok(c,"Require a partition of channel ids")
      pending.delete(id)
      return c
    })
    const [a,b]=range
    const span=[Math.min(l/a,l/b),Math.max(h/a,h/b)]
    const fit=module.exports({...base,channels,range_nm:span})
    const cover=[]
    for(const [x,y] of fit.regions_nm){
      const lo=Math.min(a*x,b*x),hi=Math.max(a*y,b*y)
      const pad=32*Number.EPSILON*(1+Math.abs(lo)+Math.abs(hi))
      ok(Number.isFinite(pad),"Unresolved wavelength scale")
      const prev=cover.at(-1)
      if(prev&&lo-pad<=prev[1])prev[1]=Math.max(prev[1],hi+pad)
      else cover.push([lo-pad,hi+pad])
    }
    scales.push({source,ids,range,normalized_nm:fit.regions_nm})
    regions=intersect(regions,cover)
    for(const row of fit.reports){
      reports.push({...row,scale_group:scales.length-1})
      if(row.used)used++
    }
  }
  ok(pending.size===0,"Assign every channel to a wavelength group")
  const status=!used?"unresolved":!regions.length?"excluded":used<reports.length?"partial":"outer_only"
  return {status,reports,scales,regions_nm:regions}
}
