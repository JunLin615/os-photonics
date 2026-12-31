'use strict'
// Project the common offset out of all raw-count strips. Positive gain
// fixes which optical endpoint controls each side of a strip.
const check=(ok,message)=>{if(!ok)throw new RangeError(message)}
const pair=x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)&&x[0]<=x[1]
const named=x=>typeof x==='string'&&x.trim()

function reading({counts,error_counts}){
  const span=[counts-error_counts,counts+error_counts]
  check(Number.isFinite(counts)&&Number.isFinite(error_counts)&&error_counts>=0&&pair(span),
    'Supply finite counts and nonnegative error_counts')
  return span
}

function project({dark_counts,gain_counts,standards},observations,ranges,inner){
  let [lo,hi]=gain_counts
  const strips=[[dark_counts,[0,0]],...standards]
  for(const {index,limits} of observations)strips.push([limits,ranges[index]])
  // dark >= a - g*x and dark <= b - g*y for every pair.
  for(const [[a],left] of strips)for(const [[,b],right] of strips){
    const slope=left[inner?0:1]-right[inner?1:0]
    const delta=a-b
    if(slope>0)lo=Math.max(lo,delta/slope)
    else if(slope<0)hi=Math.min(hi,delta/slope)
    else if(delta>0)return null
    if(lo>hi)return null
  }
  if(!inner)return [lo,hi]
  const gain=lo+(hi-lo)/2
  let lower=dark_counts[0],upper=dark_counts[1]
  for(const [[a,b],[l,h]] of strips){
    lower=Math.max(lower,a-gain*l)
    upper=Math.min(upper,b-gain*h)
  }
  if(lower>upper)return null
  const dark=lower/2+upper/2
  if(!strips.every(([[a,b],[l,h]])=>a<=dark+gain*l&&dark+gain*h<=b))return null
  return {gain_counts:gain,dark_counts:dark}
}

module.exports=function meters(instruments,rows,max_boxes){
  check(Array.isArray(instruments),'Supply instruments as a list')
  const configs=new Map()
  for(const {id,source,dark_counts,gain_counts,references} of instruments){
    check(named(id)&&named(source)&&!configs.has(id)&&pair(dark_counts)&&pair(gain_counts)&&
      gain_counts[0]>0&&Array.isArray(references)&&references.length,'Check calibration bounds and provenance')
    const standards=references.map(r=>{
      check(Number.isFinite(r.power)&&r.power>=0&&r.power<=1,'Supply known standard power fraction')
      return [reading(r),[r.power,r.power]]
    })
    configs.set(id,{dark_counts,gain_counts,standards})
  }
  const observations=[]
  rows.forEach((row,index)=>{
    if(row.instrument===undefined){
      check(row.counts===undefined&&row.error_counts===undefined,'Name the instrument for raw counts')
      return
    }
    check(configs.has(row.instrument)&&['fit','verify','holdout'].includes(row.role)&&
      row.value===undefined&&row.abs_error===undefined,'Use raw observations only with a known instrument')
    observations.push({index,id:row.id,instrument:row.instrument,role:row.role,limits:reading(row)})
  })
  const groups=[]
  let work=0
  for(const [id,meter] of configs){
    const all=observations.filter(r=>r.instrument===id)
    check(all.length,'Unused instrument')
    const fit=all.filter(r=>r.role==='fit'),joint=all.filter(r=>r.role!=='holdout')
    const held=all.filter(r=>r.role==='holdout')
    work+=max_boxes*(1+meter.standards.length+joint.length+1)**2*(4+2*held.length)
    check(work<=5e7,'Reduce calibration size or box budget')
    groups.push({id,meter,fit,joint})
  }
  function evaluate(ranges,condition){
    const calibration=[]
    for(const {id,meter,fit,joint} of groups){
      const selected=condition?joint:fit
      const gain_range=project(meter,selected,ranges,false)
      if(!gain_range)return null
      calibration.push({id,gain_range,witness:project(meter,selected,ranges,true)})
    }
    return calibration
  }
  function overlaps(ranges,condition,row){
    const {meter,fit,joint}=groups.find(g=>g.id===row.instrument)
    return !!project(meter,[...(condition?joint:fit),row],ranges,false)
  }
  return {observations,evaluate,overlaps}
}
