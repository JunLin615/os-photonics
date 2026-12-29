"use strict"
const clip=require("./clip.cjs")
const dot=(p,u)=>p[0]*u[0]+p[1]*u[1]
const mag=p=>Math.hypot(...p)
const nn=x=>Number.isFinite(x)&&x>=0
// Invert one-sided Poisson Chernoff tails. Return outward endpoints.
function meanCounts(k,t){
  if(!Number.isSafeInteger(k)||k<0||k>1e9)throw Error("Expected integer photoelectron counts")
  if(k===0)return [0,t]
  const excess=x=>x-k-k*Math.log1p((x-k)/k)-t
  let a=0,b=k,c=k,d=2*(k+t+Math.sqrt(2*k*t))
  for(let i=0;i<64;i++){
    const l=(a+b)/2,h=(c+d)/2
    if(excess(l)>0)a=l;else b=l
    if(excess(h)>0)d=h;else c=h
  }
  return [Math.max(0,a-1e-12*k),d+1e-12*d]
}

module.exports=function phasefit(input){
  const {counting,frames,source}=input
  if(counting===undefined)return fit(input)
  const {model,alpha,wavelength_nm:w,qe}=counting
  if(model!=="poisson"||!nn(alpha)||alpha<1e-12||alpha>=1||!nn(w)||w===0||
     !Array.isArray(qe)||qe.length!==2||!qe.every(x=>nn(x)&&x>0&&x<=1)||
     typeof counting.source!=="string"||!counting.source.trim()||
     !Array.isArray(frames)||frames.length<3||frames.length>48)
    throw Error("Invalid counting experiment")
  if(frames.some(f=>f.saturated!==false))return {source,status:"unresolved",reason:"saturation"}
  const t=Math.log(4*frames.length/alpha),energy=6.62607015e-34*299792458/(w*1e-9)
  const converted=frames.map(f=>{
    if(!nn(f.seconds)||!f.seconds||f.balanced_W!==undefined||f.error_W!==undefined)
      throw Error("Use positive exposure time and raw counts only")
    const [p,m]=[f.plus_e,f.minus_e].map((n,j)=>meanCounts(n,t).map(x=>x*energy/(f.seconds*qe[j])))
    const lo=p[0]-m[1],hi=p[1]-m[0]
    return {time_s:f.time_s,modulation:f.modulation,phase_rad:f.phase_rad,phase_error_rad:f.phase_error_rad,saturated:false,
      balanced_W:(lo+hi)/2,error_W:(hi-lo)/2}
  })
  return {...fit({...input,frames:converted}),counting,converted}
}

function fit({source,stationary,cross_limit_W:C,frames,offset_drift}){
  if(typeof source!=="string"||!source.trim()||!nn(C)||!C||
     !Array.isArray(frames)||frames.length<3||frames.length>48)
    throw Error("Supply provenance, positive interference limit and 3–48 frames")
  const fail=reason=>({source,status:"unresolved",reason})
  if(stationary!==true)return fail("stationarity")
  const drift=offset_drift!==undefined
  const slope=offset_drift?.range_W_s
  if(drift&&(!Array.isArray(slope)||slope.length!==2||!slope.every(Number.isFinite)||
    slope[1]<slope[0]||frames.length>16||!frames.every(f=>Number.isFinite(f.time_s))||
    ![offset_drift.source,offset_drift.clock].every(x=>typeof x==="string"&&x.trim())))
    throw Error("Require a sourced offset slope interval, common clock and up to 16 timestamps")
  const rows=[]
  for(const {phase_rad:t,phase_error_rad:e,balanced_W:y,error_W:f,saturated,modulation,time_s} of frames){
    if(saturated!==false)return fail("saturation")
    if(!Number.isFinite(t)||!nn(e)||!Number.isFinite(y)||!nn(f))
      throw Error("Invalid phase or balanced power")
    const {phasor=[1,0],radius=0}=modulation??{}
    if(modulation!==undefined&&(!modulation||typeof modulation.source!=="string"||
      !modulation.source.trim()||!Array.isArray(modulation.phasor)||phasor.length!==2||
      !phasor.every(Number.isFinite)||mag(phasor)>1+1e-10||!nn(radius)))
      throw Error("Specify a sourced complex modulation and absolute disk radius")
    const [x,z]=phasor,c=Math.cos(t),s=Math.sin(t)
    const b=y/C/2,r=f/C/2+radius+2*mag(phasor)*Math.sin(Math.min(Math.PI,e)/2)
    if(!Number.isFinite(b)||!Number.isFinite(r)||Math.abs(b)>1e10)
      throw Error("Unresolved power scale")
    rows.push({time_s,u:[x*c+z*s,x*s-z*c],lo:b-r,hi:b+r})
  }
  // Outer polygon of the unit disk. Coordinates are cross_W divided by C.
  const n=64,scale=1/Math.cos(Math.PI/n)
  let v=Array.from({length:n},(_,i)=>{
    const a=(2*i+1)*Math.PI/n
    return [scale*Math.cos(a),scale*Math.sin(a)]
  })
  let determinant=0,inside=true
  const lower=[],upper=[]
  // Constraints d·p + g m <= h after eliminating a shared intercept,
  // where m is the physical slope. Opposite signs eliminate m without
  // dividing by a potentially small difference between timestamps.
  function restrict(d,h){
    if(!Number.isFinite(h)||!d.every(Number.isFinite))throw Error("Unresolved slope scale")
    const slack=64*Number.EPSILON*(1+Math.abs(h)+mag(d))
    if(h < -slack-1e-12)inside=false
    v=clip(v,p=>dot(p,d)-h-slack)
  }
  for(const a of rows)for(const b of rows){
    if(a===b)continue
    // A shared offset must lie above each low and below every high.
    const d=[b.u[0]-a.u[0],b.u[1]-a.u[1]]
    const slack=32*Number.EPSILON*(1+Math.abs(a.lo)+Math.abs(b.hi))
    const h=b.hi-a.lo+slack
    const g=drift?(b.time_s-a.time_s)/C/2:0
    if(!Number.isFinite(g))throw Error("Unresolved timestamps")
    if(g===0)restrict(d,h)
    else{
      const limit=g*(g>0?slope[0]:slope[1])
      restrict(d,h-limit+32*Number.EPSILON*Math.abs(limit))
      ;(g>0?upper:lower).push({d,h,g:Math.abs(g)})
    }
    if(!v.length)return fail("inconsistent_frames")
    for(const c of rows)determinant=Math.max(determinant,
      Math.abs(d[0]*(c.u[1]-a.u[1])-d[1]*(c.u[0]-a.u[0])))
  }
  if(determinant<1e-10)return fail("phase_rank")
  for(const l of lower)for(const u of upper){
    const norm=Math.max(l.g,u.g),a=u.g/norm,b=l.g/norm
    restrict(l.d.map((x,i)=>a*x+b*u.d[i]),a*l.h+b*u.h+
      32*Number.EPSILON*(a*Math.abs(l.h)+b*Math.abs(u.h)))
    if(!v.length)return fail("inconsistent_frames")
  }
  let near=inside?[0,0]:v[0]
  for(let i=0;i<v.length;i++){
    const a=v[i],b=v[(i+1)%v.length],d=[b[0]-a[0],b[1]-a[1]]
    const t=dot(d,d)?Math.max(0,Math.min(1,-dot(a,d)/dot(d,d))):0
    const p=[a[0]+t*d[0],a[1]+t*d[1]]
    if(mag(p)<mag(near))near=p
  }
  if(mag(near)>1+1e-12)return fail("power_limit")
  const range=values=>[Math.min(...values),Math.max(...values)]
  const axes=[0,1].map(i=>range(v.map(p=>Math.min(1,Math.max(-1,p[i]))*C)))
  const amplitude_W=[Math.min(1,mag(near))*C,Math.min(1,Math.max(...v.map(mag)))*C]
  const center=Math.atan2(near[1],near[0])
  const phase_rad=mag(near)<=1e-10?null:range(v.map(p=>
    center+Math.atan2(near[0]*p[1]-near[1]*p[0],dot(near,p))))
  return {source,status:phase_rad?"bounded":"phase_unresolved",
    real_W:axes[0],imag_W:axes[1],amplitude_W,phase_rad}
}
