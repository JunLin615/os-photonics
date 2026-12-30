"use strict"
const substrate=require("./substrate2d.cjs")
const pi=Math.PI
const positive=x=>Number.isFinite(x)&&x>0
module.exports=function subfocus({glass_edges_deg:edges,source,device,power_W,length_y_m,pupil,focus_nm=[0,0],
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
    const below=device.incidence_side==='substrate'
    const m=below?device.substrate_n/(device.background_n??1):1
    const critical=Math.asin(1/m)
    for(const {amplitude:[x,y],range_deg:[l,h]} of pupil){
      const lo=l*pi/180,hi=h*pi/180
      const cuts=[lo,...[-critical,critical].filter(a=>below&&lo<a&&a<hi),hi]
      for(let i=1;i<cuts.length;i++){
        const a=cuts[i-1],b=cuts[i]
        const count=Math.ceil(n*(b-a)*2/pi)
        const stretch=below&&m>1
        panel_phase=Math.max(panel_phase,k*m*Math.hypot(...focus_nm)*(b-a)*(stretch?pi/2:1)/count)
        substrate.integrate(1,count,(u,weight)=>{
          // Zero endpoint slopes remove square-root critical cusps.
          const t=a+(b-a)*(stretch?Math.sin(pi*u/2)**2:u)
          const W=weight*(b-a)*(stretch?pi*Math.sin(pi*u)/2:1)
          const s=Math.sin(t),c=Math.cos(t)
          const phase=-k*m*(s*focus_nm[0]+(below?-c:c)*focus_nm[1])
          const re=Math.cos(phase)/Math.sqrt(energy),im=Math.sin(phase)/Math.sqrt(energy)
          out.push({s,c,A:[x*re-y*im,x*im+y*re],W})
        })
      }
    }
    return out
  }
  if(edges!==undefined) {
    if(device.incidence_side!=='substrate'||!Array.isArray(edges)||edges.length<2||edges.length>65||
      edges[0]!==-90||edges.at(-1)!==90||
      !edges.every((v,i)=>Number.isFinite(v)&&(!i||v>edges[i-1])))
      throw Error("Glass incidence requires ordered detector edges from -90 to 90")
    beam.collect=(k,m,tm,radiation,n)=>require('./glassbins.cjs')(
      edges,pupil,focus_nm,energy,power_W,k,m,tm,radiation,n,substrate.integrate)
  }
  const solve=n=>substrate.focus(device,n,beam)
  const a=solve(panels),{field,...b}=solve(2*panels)
  const change=Object.fromEntries(["upper","lower"].map(side=>[side,b[side].total-a[side].total]))
  const cell_l1=b.cells.flat().reduce((s,x,i)=>s+Math.abs(x-a.cells[Math.floor(i/b.cells[0].length)][i%b.cells[0].length]),0)
  if(edges) {
    change.detector_l1=b.glass_bins.reduce((s,r,i)=>s+Math.abs(r.total_W-a.glass_bins[i].total_W),0)/power_W
    change.detector_closure=b.glass_bins.reduce((s,r)=>s+r.total_W,0)/power_W-b.lower.total
  }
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
