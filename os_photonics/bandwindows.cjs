"use strict"
const span=r=>Array.isArray(r)&&r.length===2&&r.every(Number.isFinite)&&r[0]>0&&r[0]<r[1]
const label=s=>typeof s==="string"&&s.trim()
module.exports=function bandwindows({source,kind,specimen,instrument,angle_deg,polarization,
  target_nm:target,readings,offset_radius_nm:radius,illumination,affine}){
  if(![source,specimen,instrument].every(label)||!["measured","synthetic","calculated"].includes(kind)||
    !Number.isFinite(angle_deg)||Math.abs(angle_deg)>=90||!["p","s","unpolarized"].includes(polarization)||
    !span(target)||!Array.isArray(readings)||!readings.length||readings.length>512)
    throw Error("Supply one channel and rectangular wavelength windows")
  if(affine!==undefined&&(radius!==undefined||illumination!==undefined))
    throw Error("Affine calibration requires a single target and its own offset range")
  const ids=new Set(),points=new Set(target)
  for(const row of readings){
    const {id,range_nm:r,T,abs_error_T:e}=row
    if(!label(id)||ids.has(id)||!span(r)||!Number.isFinite(T)||!Number.isFinite(e)||e<0||
      Object.keys(row).some(k=>!["id","range_nm","T","abs_error_T"].includes(k)))
      throw Error("Invalid reading or mixed conditions")
    ids.add(id)
    for(const w of r)points.add(w)
  }
  if(illumination!==undefined){
    if(!label(illumination.source)||!Array.isArray(illumination.bins)||
       !illumination.bins.length||illumination.bins.length>128||readings.length>128)
      throw Error("Supply a fixed-axis illumination with at most 128 readings and bins")
    for(const {range_nm:r,power_W:p} of illumination.bins){
      if(!span(r)||!Number.isFinite(p)||p<=0)throw Error("Invalid rectangular source bin")
      for(const t of r)points.add(t)
    }
  }
  const knots_nm=[...points].sort((a,b)=>a-b),n=knots_nm.length
  const ix=new Map(knots_nm.map((w,i)=>[w,i]))
  const edges=[],guard_nm=32*Number.EPSILON*(knots_nm[n-1]-knots_nm[0])
  for(let i=1;i<n;i++){
    const d=knots_nm[i]-knots_nm[i-1]
    if(!(d>100*guard_nm))throw Error("Wavelength interval below numerical resolution")
    edges.push([i-1,i,d],[i,i-1,0])
  }
  // Unknown F is the cumulative integral of T over vacuum wavelength.
  // An edge i->j of weight c means F[j]-F[i] <= c.
  for(const {id,range_nm:[a,b],T,abs_error_T:e} of readings){
    const l=ix.get(a),r=ix.get(b)
    edges.push([l,r,Math.min(1,T+e)*(b-a)+guard_nm,id],
      [r,l,-Math.max(0,T-e)*(b-a)+guard_nm,id])
  }
  function optimize(start,end,all=false){
    const d=Array(n).fill(Infinity)
    d[start]=0
    for(let pass=0;pass<n;pass++){
      let changed=false
      for(const [u,v,c] of edges){
        if(!Number.isFinite(c))throw Error("Invalid integral scale")
        if(d[u]+c<d[v]){
          d[v]=d[u]+c
          changed=true
        }
      }
      if(!changed)break
      if(pass===n-1)throw Error("Inconsistent passive intervals or numerical precision")
    }
    if(all)return d
    const active=new Set()
    for(const [i,j,c,id] of edges)if(id&&Math.abs(d[j]-d[i]-c)<=2*guard_nm)active.add(id)
    const segment_T=d.slice(1).map((v,i)=>(v-d[i])/(knots_nm[i+1]-knots_nm[i]))
    return {segment_T,active_ids:[...active],integral_nm:d[end]}
  }
  const [l,r]=target.map(w=>ix.get(w)),width=target[1]-target[0]
  const high=optimize(l,r),low=optimize(r,l)
  low.integral_nm=-low.integral_nm
  // A common positive offset moves measured windows towards longer
  // wavelengths. Keep the graph fixed and shift the target by -offset.
  function registration(radius){
    if(!Number.isFinite(radius)||radius<0||radius>=Math.min(target[0],knots_nm[0])||n>132)
      throw Error("Invalid common wavelength offset or too many calibration knots")
    const dist=knots_nm.map((_,i)=>optimize(i,i,true))
    const breaks=new Set([-radius,0,radius])
    for(const w of knots_nm)for(const t of target)
      if(Math.abs(t-w)<radius)breaks.add(t-w)
    const cut=[...breaks].sort((a,b)=>a-b)
    function extreme(s,t){
      let best=-Infinity,offset_nm=0
      if(!radius)return {offset_nm,value:dist[ix.get(s)][ix.get(t)]}
      for(let j=1;j<cut.length;j++){
        const left=cut[j-1],right=cut[j],mid=(left+right)/2
        // Minimum of affine paths. Slopes can only be -1, 0 or +1.
        const cost=[Infinity,Math.max(0,t-s),Infinity]
        for(let i=0;i<n;i++)for(let k=0;k<n;k++){
          const up=knots_nm[i]-s,down=t-knots_nm[k]
          const p=up+mid>0,q=down-mid>0
          const h=1+Number(p)-Number(q)
          cost[h]=Math.min(cost[h],dist[i][k]+(p?up:0)+(q?down:0))
        }
        const [fall,flat,rise]=cost
        for(const x of [left,right,(fall-rise)/2]){
          if(!(x>=left&&x<=right))continue
          const value=Math.min(flat,fall-x,rise+x)
          if(value>best){best=value;offset_nm=x}
        }
      }
      return {offset_nm,value:best}
    }
    const hi=extreme(...target),lo=extreme(target[1],target[0])
    return {mean_T:[Math.max(0,-lo.value/width),Math.min(1,hi.value/width)],
      low_offset_nm:lo.offset_nm,high_offset_nm:hi.offset_nm}
  }
  function drift(steps){
    if(!Number.isInteger(steps)||steps<2||steps>256||n>48||readings.length>32||
       illumination.bins.length>24||!Number.isFinite(radius)||radius<=0)
      throw Error("Use positive offset, 2 to 256 steps, 48 knots, 32 readings and 24 source bins at most")
    const rate=illumination.bins.reduce((sum,b)=>sum+b.power_W/(b.range_nm[1]-b.range_nm[0]),0)
    const incident=illumination.bins.reduce((sum,b)=>sum+b.power_W,0)
    const pad=rate*radius/steps
    if(!Number.isFinite(pad)||radius>=knots_nm[0])throw Error("Invalid wavelength drift scale")
    let lower=Infinity,upper=-Infinity,low_W=Infinity,high_W=-Infinity
    let low_offset_nm,high_offset_nm
    for(let j=0;j<=steps;j++){
      // Positive calibration error moves both measured edges to the red.
      // Work on nominal measurement coordinates to keep all rows fixed.
      const shift=radius*(2*j/steps-1)
      const bins=illumination.bins.map(b=>({...b,range_nm:b.range_nm.map(x=>x-shift)}))
      const r=bandwindows({source,kind,specimen,instrument,angle_deg,polarization,readings,
        target_nm:readings[0].range_nm,illumination:{...illumination,bins}}).mixture
      lower=Math.min(lower,r.transmitted_W[0])
      upper=Math.max(upper,r.transmitted_W[1])
      if(r.low.witness_W<low_W){low_W=r.low.witness_W;low_offset_nm=shift}
      if(r.high.witness_W>high_W){high_W=r.high.witness_W;high_offset_nm=shift}
    }
    return {steps,pad_W:pad,low_W,high_W,low_offset_nm,high_offset_nm,
      transmitted_W:[Math.max(0,lower-pad),Math.min(incident,upper+pad)]}
  }
  function mixture(){
    const coefficients=Array(n).fill(0)
    let incident_W=0
    for(const {range_nm:[a,b],power_W:p} of illumination.bins){
      incident_W+=p
      coefficients[ix.get(a)]-=p/(b-a)
      coefficients[ix.get(b)]+=p/(b-a)
    }
    if(n>260||!Number.isFinite(incident_W)||!coefficients.every(Number.isFinite))
      throw Error("Invalid density or too many mixture knots")
    const initial=optimize(0,0,true)
    function endpoint(sign){
      const {dual,primal,segment_T,iterations,violation_nm}=require("./mix.cjs")(
        knots_nm,edges,initial,coefficients.map(x=>sign*x))
      if(!Number.isFinite(dual+primal)||Math.abs(dual-primal)>1e-8*incident_W||
        violation_nm>1e-10*(knots_nm[n-1]-knots_nm[0]))throw Error("Unresolved mixture")
      return {bound_W:sign*dual,witness_W:sign*primal,segment_T,iterations,violation_nm}
    }
    const low=endpoint(-1),high=endpoint(1)
    return {source:illumination.source,incident_W,low,high,
      ...(radius>0?{registration:drift(illumination.offset_steps??32)}:{}),transmitted_W:[
      Math.max(0,low.bound_W),Math.min(incident_W,high.bound_W)]}
  }
  return {source,knots_nm,guard_nm,low,high,
    ...(affine===undefined?{}:{affine:require("./windowaxis.cjs")(affine,knots_nm,
      knots_nm.map((_,i)=>optimize(i,i,true)),target)}),
    ...(illumination?{mixture:mixture()}:{}),
    ...(radius===undefined?{}:{registration:registration(radius)}),
    mean_T:[Math.max(0,low.integral_nm/width),Math.min(1,high.integral_nm/width)]}
}
