"use strict"
const clip=require("./clip.cjs")
const dot=(p,u)=>p[0]*u[0]+p[1]*u[1]
const mag=p=>Math.hypot(...p)
const nn=x=>Number.isFinite(x)&&x>=0
module.exports=function phasefit({source,stationary,cross_limit_W:C,frames}){
  if(typeof source!=="string"||!source.trim()||!nn(C)||!C||
     !Array.isArray(frames)||frames.length<3||frames.length>48)
    throw Error("Supply provenance, positive interference limit and 3–48 frames")
  const fail=reason=>({source,status:"unresolved",reason})
  if(stationary!==true)return fail("stationarity")
  const rows=[]
  for(const {phase_rad:t,phase_error_rad:e,balanced_W:y,error_W:f,saturated} of frames){
    if(saturated!==false)return fail("saturation")
    if(!Number.isFinite(t)||!nn(e)||!Number.isFinite(y)||!nn(f))
      throw Error("Invalid phase or balanced power")
    const b=y/C/2,r=f/C/2+2*Math.sin(Math.min(Math.PI,e)/2)
    if(!Number.isFinite(b)||!Number.isFinite(r)||Math.abs(b)>1e10)
      throw Error("Unresolved power scale")
    rows.push({u:[Math.cos(t),Math.sin(t)],lo:b-r,hi:b+r})
  }
  // Outer polygon of the unit disk. Coordinates are cross_W divided by C.
  const n=64,scale=1/Math.cos(Math.PI/n)
  let v=Array.from({length:n},(_,i)=>{
    const a=(2*i+1)*Math.PI/n
    return [scale*Math.cos(a),scale*Math.sin(a)]
  })
  let determinant=0
  for(const a of rows)for(const b of rows){
    if(a===b)continue
    // A shared offset must lie above each low and below every high.
    const d=[b.u[0]-a.u[0],b.u[1]-a.u[1]]
    const slack=32*Number.EPSILON*(1+Math.abs(a.lo)+Math.abs(b.hi))
    v=clip(v,p=>dot(p,d)-(b.hi-a.lo)-slack)
    if(!v.length)return fail("inconsistent_frames")
    for(const c of rows)determinant=Math.max(determinant,
      Math.abs(d[0]*(c.u[1]-a.u[1])-d[1]*(c.u[0]-a.u[0])))
  }
  if(determinant<1e-10)return fail("phase_rank")
  const inside=rows.every(a=>rows.every(b=>a.lo<=b.hi+1e-12))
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
