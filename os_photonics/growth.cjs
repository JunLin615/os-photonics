"use strict"
const terminal=require("./deposition.cjs").terminal
const predict=require("./calibrate.cjs").weightedPower
function check(ok,msg){if(!ok)throw Error(msg)}

module.exports=function growth(q){
  const {source,kind,instrument,specimen,stages,base,delta_chi2,probes=[]}=q
  check(Array.isArray(stages)&&stages.length>=2&&stages.length<=10&&Array.isArray(probes),
    "Use 2 to 10 growth stages and optional probes")
  const ids=new Set()
  function identify(row){
    check(typeof row.id==="string"&&row.id.trim()&&!ids.has(row.id),"Duplicate or missing id")
    ids.add(row.id)
  }
  probes.forEach(p=>{check(p.window_s===undefined,"Use shutter timing on stage observations");identify(p)})
  const budget=stages.map(s=>{
    let samples=0,transitions=0
    for(const frame of s.frames)if(frame.observations.some(o=>o.split==="fit"&&o.window_s!==undefined))
      transitions+=(s.max_tick+1)*(frame===s.frames[0]?1:s.max_tick+1)*(frame.observations.length+(s.rate_model==="tickwise"?s.max_tick*(frame.observations.filter(o=>o.window_s!==undefined).length===2?8:1):0))
    for(const frame of s.frames) for(const o of frame.observations){
      identify(o);samples+=o.samples.length
    }
    return transitions+(s.max_tick+1)*(s.frames.length+samples*(base.layers.length+stages.length+(base.back_layers?.length??0)))
  })
  function request(i,stack){
    const {layer,rate_nm_s,frames,max_tick,quantum_nm}=stages[i]
    return {source,kind,instrument,specimen,base:stack,delta_chi2,layer,rate_nm_s,rate_model:stages[i].rate_model,frames,max_tick,quantum_nm}
  }
  let remaining=1e6
  function spend(n){
    remaining-=n
    check(remaining>=0,"Reduce stage grid, samples or reachable prefixes")
  }
  // Only the terminal thickness, not the internal trajectory, remains
  // in the optical model seen by subsequent stages.
  let candidates=[{ticks:[],chi2:0,stack:base}]
  const counts=[]
  for(const [i,stage] of stages.entries()){
    const next=[]
    for(const {ticks,chi2,stack} of candidates){
      spend(budget[i])
      const {cost=[]}=terminal(request(i,stack),"costs")
      cost.forEach((v,j)=>{
        if(!Number.isFinite(v))return
        check(Number.isFinite(chi2+v)&&next.length<20000,"Too many endpoints or residual overflow")
        const layer={...stage.layer,thickness_nm:j*stage.quantum_nm}
        next.push({ticks:[...ticks,j],chi2:chi2+v,stack:{...stack,layers:[layer,...stack.layers]}})
      })
    }
    counts.push(next.length)
    if(!next.length)return {source,status:"no_grid_path",counts}
    candidates=next
  }
  const best=candidates.reduce((a,b)=>a.chi2<=b.chi2?a:b)
  const paired=stages.filter(s=>s.rate_model==="tickwise").flatMap(s=>s.frames).filter(f=>f.observations.filter(o=>o.window_s!==undefined).length===2).length
  const pad=paired?1e-8*(paired+best.chi2+delta_chi2)/(1-1e-8):0
  const retained=candidates.filter(c=>c.chi2<=best.chi2+delta_chi2+pad+1e-10*(1+best.chi2))
  let stack=base
  const histories=best.ticks.map((tick,i)=>{
    const result=terminal(request(i,stack),tick)
    stack=result.final_stack
    return {path:result.path,chi2:result.chi2,holdout_chi2:result.holdout_chi2}
  })
  const predictions=probes.map(p=>{
    spend(retained.length*p.samples.length*(stack.layers.length+(stack.back_layers?.length??0)))
    const values=retained.map(c=>predict(c.stack,p))
    const min=Math.min(...values),max=Math.max(...values)
    return {id:p.id,range:[min,max],minimum_ticks:retained[values.indexOf(min)].ticks,
      maximum_ticks:retained[values.indexOf(max)].ticks}
  })
  return {source,kind,instrument,specimen,status:"grid_solution",counts,chi2:best.chi2,
    ...(pad?{projection_pad_chi2:pad}:{}),histories,best_ticks:best.ticks,final_stack:stack,predictions,
    retained:retained.map(({ticks,chi2})=>({ticks,chi2}))}
}
