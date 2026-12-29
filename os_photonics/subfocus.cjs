"use strict"
const substrate=require("./substrate2d.cjs")
const pi=Math.PI
const positive=x=>Number.isFinite(x)&&x>0
module.exports=function subfocus({source,device,power_W,length_y_m,pupil,focus_nm=[0,0],
  panels=4,atol=1e-6}){
  if(!(typeof source==="string"&&source.trim()&&positive(power_W)&&positive(length_y_m)
    &&device.angle_deg===undefined&&device.panels===undefined&&device.rtol===undefined&&
    Number.isInteger(panels)&&panels>0&&panels<=24&&positive(atol)&&
    Array.isArray(focus_nm)&&focus_nm.length===2&&focus_nm.every(Number.isFinite)&&
    Array.isArray(pupil)&&pupil.length&&pupil.length<=32))
    throw Error("Specify device, pupil, focus, panels 1..24, watts and length")
  let last=-90,energy=0
  for(const {amplitude:a,range_deg:d} of pupil){
    if(![a,d].every(x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite))||
      d[0]<last||d[1]<=d[0]||d[1]>90)throw Error("Use ordered disjoint forward pupil bins")
    last=d[1]
    energy+=Math.hypot(...a)**2*(d[1]-d[0])*pi/180
  }
  if(!positive(energy))throw Error("Empty or nonfinite illumination")
  let panel_phase=0
  function beam(k,n){
    const out=[]
    for(const {amplitude:[x,y],range_deg:[l,h]} of pupil){
      const count=Math.ceil(n*(h-l)/90)
      panel_phase=Math.max(panel_phase,k*Math.hypot(...focus_nm)*(h-l)*pi/(180*count))
      substrate.integrate((h-l)*pi/180,count,(t,W)=>{
        const s=Math.sin(t+l*pi/180),c=Math.cos(t+l*pi/180)
        const phase=-k*(s*focus_nm[0]+c*focus_nm[1])
        const u=Math.cos(phase)/Math.sqrt(energy),v=Math.sin(phase)/Math.sqrt(energy)
        out.push({s,c,A:[x*u-y*v,x*v+y*u],W})
      })
    }
    return out
  }
  const solve=n=>substrate.focus(device,n,beam)
  const a=solve(panels),{field,...b}=solve(2*panels)
  const change=Object.fromEntries(["upper","lower"].map(side=>[side,b[side].total-a[side].total]))
  const cell_l1=b.cells.flat().reduce((s,x,i)=>s+Math.abs(x-a.cells[Math.floor(i/b.cells[0].length)][i%b.cells[0].length]),0)
  const optical_theorem=b.extinction+b.upper.interference+b.lower.interference
  const metric=Math.max(...Object.values(change).map(Math.abs),Math.abs(b.balance),
    Math.abs(optical_theorem),Math.abs(b.supercritical-a.supercritical),cell_l1)
  const absorbed_W=power_W*b.absorbed
  const density=power_W/((device.pitch_nm*1e-9)**2*length_y_m)
  if(![metric,density,absorbed_W].every(Number.isFinite))throw Error("Unresolved normalization")
  return {...b,absorbed_W,source,power_W,length_y_m,focus_nm,
    generation_W_m3:b.cells.map(row=>row.map(x=>x*density)),
    status:metric<=atol&&panel_phase<=2*pi?"computed":"unresolved",diagnostics:{panel_phase,change,cell_l1,optical_theorem,metric,atol}}
}
