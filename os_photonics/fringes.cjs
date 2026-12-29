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

module.exports=function fringes({source,frame,positive,range_nm,stationary,channels}){
  ok(label(source)&&label(frame)&&positive==="away"&&Array.isArray(range_nm)&&
    range_nm.length===2&&range_nm.every(Number.isFinite)&&range_nm[1]>=range_nm[0]&&
    Array.isArray(channels)&&channels.length>0&&channels.length<=16,
    "Supply a fixed physical interval, signed plane and spectral channels")
  const [lo,hi]=range_nm
  let regions=[range_nm],used=0
  const reports=[],ids=new Set()
  for(const c of channels){
    const {id,wavelength_nm:w,zero_rad,zero_error_rad,calibration,frames,cross_limit_W,motion}=c
    let z=zero_rad,e=zero_error_rad
    ok(label(id)&&!ids.has(id)&&label(calibration)&&Number.isFinite(w)&&w>0&&
      Number.isFinite(z)&&Math.abs(z)<1e5&&Number.isFinite(e)&&e>=0&&
      Object.keys(c).every(k=>["id","wavelength_nm","zero_rad","zero_error_rad",
        "calibration","frames","cross_limit_W","motion"].includes(k)),
      "Supply calibrated phases at fixed vacuum wavelengths")
    ids.add(id)
    const p=w/2
    ok(Math.max(Math.abs(lo),Math.abs(hi))/p<1e8&&(hi-lo)/p<=4096,
      "Narrow the physical interval or move the phase origin")
    const fit=phasefit({source,stationary,frames,cross_limit_W})
    const row={id,fit,period_nm:p}
    reports.push(row)
    if(motion!==undefined){
      ok(motion?.repeated===true&&motion.frame===frame&&
        Object.keys(motion).every(k=>["repeated","source","clock","frame","positive",
          "history_s_nm","interpolation","window_s","motion_bound","clock_offset"].includes(k)),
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
      if(mag<=r){
        row.used=false
        row.reason="motion_phase_unresolved"
        continue
      }
      // Tangent angle of the displacement-averaged phasor disk.
      z+=Math.atan2(coherence[1],coherence[0])
      e+=Math.asin(r/mag)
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
  return {status,reports,regions_nm:regions}
}
