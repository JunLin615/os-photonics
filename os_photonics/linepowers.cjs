"use strict"
const clip=require("./clip.cjs")
const pair=a=>Array.isArray(a)&&a.length===2&&a.every(Number.isFinite)
const interval=a=>pair(a)&&a[0]<=a[1]
module.exports=function linepowers({source,lines_nm:w,only_two_lines,fixed_mix,observations}){
  const fail=reason=>({source,status:"unresolved",reason})
  if(typeof source!=="string"||!source.trim()||!pair(w)||!(0<w[0]&&w[0]<w[1])||
     !Array.isArray(observations)||observations.length<2||observations.length>128)
    throw Error("Expected provenance, two increasing wavelengths and 2 to 128 observations")
  if(only_two_lines!==true||fixed_mix!==true)return fail("source_model")
  const limits=[Infinity,Infinity],strips=[]
  for(const row of observations){
    const {gain:g,window_s:t,monitor}=row
    const bounds=[]
    for(const ch of monitor===undefined?[row]:[row,monitor]){
      if(!pair(t)||!ch||!pair(ch.window_s)||ch.window_s.some((v,i)=>v!==t[i]))return fail("timing")
      if(ch!==row&&ch.gain!==undefined)throw Error("Monitor must share the exposure gain")
      const {response:r,response_error:e,saturated,net_mW:y,error_mW:f}=ch
      if(saturated!==false)return fail("saturation")
      if(!interval(t)||!(t[0]<t[1])||!interval(g)||!(g[0]>0))return fail("exposure")
      if(!pair(r)||!pair(e)||!Number.isFinite(y)||!Number.isFinite(f)||f<0||
         !r.every((v,i)=>v>=0&&v<=1&&e[i]>=0))throw Error("Invalid response or power")
      if(y+f<0)return fail("negative_power")
      const low=r.map((v,i)=>Math.max(0,v-e[i])),high=r.map((v,i)=>Math.min(1,v+e[i]))
      const lo=Math.max(0,y-f)/g[1],hi=(y+f)/g[0]
      if(!Number.isFinite(lo+hi))return fail("numeric_range")
      for(let i=0;i<2;i++)if(low[i]>0)limits[i]=Math.min(limits[i],hi/low[i])
      strips.push(([x,y])=>low[0]*x+low[1]*y-hi,([x,y])=>lo-high[0]*x-high[1]*y)
      bounds.push({low,high,min:Math.max(0,y-f),max:y+f})
    }
    // Existence of one reciprocal gain common to both simultaneous readings.
    // Each lower constraint must lie below each upper constraint.
    if(bounds.length===2)for(const a of bounds)for(const b of bounds){
      if(a===b||!b.min||!a.max)continue
      const coefficient=a.low.map((r,i)=>r/a.max-b.high[i]/b.min)
      if(!coefficient.every(Number.isFinite))return fail("numeric_range")
      strips.push(([x,y])=>x*coefficient[0]+y*coefficient[1])
    }
  }
  if(!limits.every(Number.isFinite))return fail("unbounded_line")
  const [u,v]=limits
  let vertices=[[0,0],[u,0],[u,v],[0,v]]
  for(const dist of strips)vertices=clip(vertices,dist)
  if(!vertices.length)return fail("empty_or_degenerate_region")
  const range=xs=>[Math.min(...xs),Math.max(...xs)]
  const powers_mW=[0,1].map(i=>range(vertices.map(p=>p[i])))
  const total_mW=range(vertices.map(([a,b])=>a+b))
  const fraction=total_mW[0]>0?range(vertices.map(([a,b])=>a/(a+b))):null
  return {source,status:"bounded",vertices_mW:vertices,powers_mW,total_mW,
    first_fraction:fraction,zero_allowed:powers_mW.map(([l,h])=>l<=1e-12*h)}
}
