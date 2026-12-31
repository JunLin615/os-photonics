'use strict'
const processCase=require('./process_case.cjs')
const design=require('./design.cjs')
const check=(v,msg)=>{if(!v)throw Error(msg)}
const layers=s=>s.layers.concat(s.back_layers??[])
const vector=s=>layers(s).map(l=>l.thickness_nm)

// Exchange a finite list of active process errors with a local thickness
// search. Derivatives propose trials. The original model scores every trial.
module.exports=function exchange(input,refine,compile) {
  const {exchange:{layer_radius_nm:r,rounds=3,corner_audit=false},source,targets,stack,allowed_materials,
    scenarios=[],holdout_targets,max_evaluations=100}=input
  const n=layers(stack).length
  check(Number.isInteger(rounds)&&rounds>=1&&rounds<=10&&Array.isArray(r)&&
    r.length===n&&r.every(v=>Number.isFinite(v)&&v>=0),'Invalid exchange rounds or radii')
  const count=targets.reduce((s,t)=>s+t.samples.length,0)
  const maxCases=1+scenarios.length+2*(1+scenarios.length)+rounds
  check(n*count*rounds*(maxCases*max_evaluations+(1+scenarios.length)*count)<=8e6,
    'Reduce exchange budget')
  check(typeof corner_audit==='boolean'&&(!corner_audit||
    2**n*(1+scenarios.length)*n*(count+(holdout_targets??[]).reduce((a,t)=>a+t.samples.length,0))*(rounds+4)<=5e5),
    'Reduce full corner audit')
  const roots=[{id:'nominal'},...scenarios]
  const active=scenarios.slice(),ids=new Set(roots.map(c=>c.id))
  let serial=0
  const signature=c=>{
    const {scale,offsets}=processCase(layers(stack),c)
    return JSON.stringify([scale,offsets])
  }
  const known=new Set(roots.map(signature))
  function trial(c,signs) {
    let id
    do {id='offset-'+(++serial)} while(ids.has(id))
    ids.add(id)
    return {id,relative:c.relative??0,material_relative:c.material_relative,delta_nm:r.map((v,i)=>(c.delta_nm?.[i]??0)+v*signs[i])}
  }
  function append(c) {
    if(known.has(signature(c)))return
    active.push(c)
    known.add(signature(c))
  }
  // Include both physical extrema per axis in every search. Bounds for
  // every mixed-sign vector then follow component by component.
  for(const c of roots)for(const sign of [-1,1])append(trial(c,r.map(()=>sign)))
  function audit(candidate,cases,metrics=targets) {
    const a=design({candidates:[{id:'candidate',stack:candidate}],targets:metrics,
      scenarios:cases,source,allowed_materials}).evaluated[0]
    check(a.process_compatible,'Infeasible thickness under independent process errors')
    return a
  }
  audit(stack,active)
  const specs=targets.map(t=>({...t,rows:t.samples.map(s=>compile(stack,s,t.quantity))}))
  const history=[],candidates=[stack]
  let current=stack
  for(let round=0;round<rounds;round++) {
    const res=refine({...input,stack:current,scenarios:active,holdout_targets:undefined})
    current=res.quantized?.stack??res.stack
    candidates.push(current)
    const d=vector(current)
    const tested=res.quantized?.training??res.training
    const trials=[],seen=new Set(known)
    for(const c of roots) {
      const x=d.map(processCase(layers(stack),c).deposit)
      for(const t of specs) {
        const gradients=t.rows.map(fn=>fn(x).gradient)
        const options=t.reduction==='mean'?[d.map((_,i)=>gradients.reduce(
          (s,g,j)=>s+g[i]*t.samples[j].weight,0))]:gradients
        for(const g of options) {
          const offset=trial(c,Array.from(g,v=>Math.sign(v)*(t.direction==='max'?-1:1)))
          const key=signature(offset)
          if(!seen.has(key)) {trials.push(offset);seen.add(key)}
        }
      }
    }
    const proposed=audit(current,trials).binding
    const chosen=trials.find(t=>t.id===proposed.condition)
    const worse=chosen&&proposed.score<tested.binding.score-1e-12
    history.push({round,thickness_nm:d,evaluations:res.evaluations,search:res.status,
      active:tested.binding,proposed,trials:trials.length,added:worse?chosen:null})
    if(!worse) break
    append(chosen)
  }
  const search_scenarios=active.slice()
  if(corner_audit) {
    for(const c of roots)for(let mask=0;mask<2**n;mask++)
      append(trial(c,r.map((_,j)=>mask&(1<<j)?1:-1)))
  }
  // Compare all realizable designs over the same accumulated set.
  const scores=candidates.map(s=>audit(s,active).binding.score)
  const eligible=scores.slice(1)
  const selected=eligible.indexOf(Math.max(...eligible))+1
  const chosen=candidates[selected]
  return {source,status:history.at(-1).added?'round_limit':'no_worse_trial',
    layer_radius_nm:r,history,corner_audit,search_scenarios,scenarios:active,scores,selected,stack:chosen,
    initial:audit(stack,active),training:audit(chosen,active),
    holdout:holdout_targets===undefined?null:audit(chosen,active,holdout_targets)}
}
