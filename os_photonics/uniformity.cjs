"use strict"
const compile=require("./marginbound.cjs").compile
const check=(v,msg)=>{if(!v)throw Error(msg)}
const named=v=>typeof v==="string"&&v.trim()
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i))

// Keep all disconnected admissible scale bins. Dilation by the maximum
// physical excursion supplies necessary support at each other location.
function supported(active,reach,grid){
  const pad=16*Number.EPSILON*grid.at(-1)
  const prefix=[0]
  active.forEach(v=>prefix.push(prefix.at(-1)+Number(v)))
  let left=0,right=0
  return array(active.length,i=>{
    while(grid[left+1]<grid[i]-reach-pad)left++
    while(right<active.length&&grid[right]<=grid[i+1]+reach+pad)right++
    return prefix[right]>prefix[left]
  })
}
function intervals(active,grid){
  const out=[]
  active.forEach((v,i)=>{
    if(v&&!active[i-1])out.push([grid[i],grid[i+1]])
    else if(v)out.at(-1)[1]=grid[i+1]
  })
  return out
}
module.exports=function uniformity({source,specimen,instrument,kind,stack,scale_range,
    slope_per_mm:slope,bins=256,sites,passes=8,beam,layer_radius_nm}){
  check([source,specimen,instrument].every(named)&&["synthetic","measured"].includes(kind)
    &&Number.isInteger(bins)&&bins>=2&&bins<=4096&&Number.isInteger(passes)&&passes>=1&&passes<=32
    &&Array.isArray(scale_range)&&scale_range.length===2&&scale_range.every(Number.isFinite)
    &&scale_range[0]>0&&scale_range[1]>scale_range[0]&&Number.isFinite(slope)&&slope>=0
    &&Array.isArray(sites)&&sites.length&&sites.length**2*bins*passes<=4e6,
    "Check provenance, scale interval, slope and spatial budget")
  const layers=stack.layers.concat(stack.back_layers??[])
  check(layers.length&&layers.every(l=>Number.isFinite(l.thickness_nm)&&l.thickness_nm>0)
    &&sites.reduce((n,s)=>n+s.readings.length,0)*layers.length*bins<=1e6,"Check stack or work budget")
  const [lo,hi]=scale_range,step=(hi-lo)/bins
  const grid=array(bins+1,i=>i===bins?hi:lo+i*step)
  check(step>1e-13*hi,"Unresolved thickness grid")
  const radius=layer_radius_nm??layers.map(()=>0)
  check(Array.isArray(radius)&&radius.length===layers.length&&
    radius.every((x,i)=>Number.isFinite(x)&&x>=0&&x<=lo*layers[i].thickness_nm),
    "Use nonnegative additive layer radii, front then rear")
  const offsets=radius.map(v=>[-v,v]),ids=new Set()
  const positions=sites.map(({xy_mm,readings})=>{
    check(Array.isArray(xy_mm)&&xy_mm.length===2&&xy_mm.every(Number.isFinite)
      &&Array.isArray(readings)&&readings.length,"Require x,y positions and readings")
    const active=Array(bins).fill(true)
    const rows=readings.map(o=>{
      const {id,split,value,abs_error:e,quantity,angle_deg:t,wavelength_nm:w,
        polarization:p,radius_mm:r=0}=o
      check(named(id)&&!ids.has(id)&&["fit","holdout","probe"].includes(split)&&
        (split==="probe"||(Number.isFinite(value)&&Number.isFinite(e)&&e>=0))&&
        Number.isFinite(t)&&Math.abs(t)<90&&Number.isFinite(w)&&w>0&&["s","p"].includes(p)
        &&(o.coherence===undefined||stack.substrate_thickness_nm!==undefined)&&["R","T"].includes(quantity)&&Number.isFinite(r)&&r>=0,"Invalid observation")
      ids.add(id)
      const bound=compile(stack,o),offset=slope*r
      const ranges=array(bins,i=>{
        const scales=[Math.max(lo,grid[i]-offset),Math.min(hi,grid[i+1]+offset)]
        const [a,b]=bound([scales,...offsets])
        const pair=quantity==="R"?[a,b]:[1-b,1-a]
        if(split==="fit"&&(pair[0]>value+e||pair[1]<value-e))active[i]=false
        return pair
      })
      return {id,split,ranges,value,e}
    })
    return {xy_mm,active,rows,local:intervals(active,grid)}
  })
  check(positions.some(s=>s.rows.some(r=>r.split==="fit")),"No fit readings")
  let changed=true,count=0
  while(changed&&count<passes){
    count++;changed=false
    for(const a of positions)for(const b of positions)if(a!==b){
      const d=Math.hypot(...a.xy_mm.map((x,i)=>x-b.xy_mm[i]))
      const allowed=supported(b.active,slope===0?0:slope*d,grid)
      for(let i=0;i<bins;i++)if(a.active[i]&&!allowed[i]){
        a.active[i]=false
        changed=true
      }
    }
  }
  let excluded=positions.some(p=>!p.active.some(Boolean))
  const selection=beam===undefined||excluded?undefined:require('./cut.cjs')(positions,grid,slope,beam)
  if(selection?.status==="excluded")excluded=true
  const results=positions.map(({xy_mm,active,local,rows})=>{
    const predictions=excluded?[]:rows.filter(o=>o.split!=="fit").map(({id,split,ranges,value,e})=>{
      const possible=ranges.filter((_,i)=>active[i])
      const range=[Math.min(...possible.map(v=>v[0])),Math.max(...possible.map(v=>v[1]))]
      return {id,range,...(split==="holdout"?{excluded:possible.every(([l,h])=>l>value+e||h<value-e)}:{})}
    })
    return {xy_mm,local,scale:excluded?[]:intervals(active,grid),predictions}
  })
  return {source,specimen,kind,instrument,step,passes:count,sites:results,beam:selection,
    status:excluded?"excluded":changed?"budget":"possible"}
}
