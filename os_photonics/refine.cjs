'use strict'
const design=require('./design.cjs')
const slope=require('./slope.cjs')
const check=(ok,msg)=>{ if (!ok) throw new RangeError(msg) }

module.exports=function refine({stack,source,targets,scenarios=[],allowed_materials,
  quantum_nm,max_evaluations=100,smoothing=0.002,step_nm=2,holdout_targets}) {
  const layers=stack.layers, n=layers.length
  check(n>0 && Number.isInteger(max_evaluations) && max_evaluations>=1 &&
    Number.isFinite(smoothing) && smoothing>=1e-8 && Number.isFinite(step_nm) && step_nm>0 &&
    targets.reduce((s,t)=>s+t.samples.length,0)*n*(1+scenarios.length)*max_evaluations<=5e6,
    'Invalid refinement controls or budget exceeded')
  const audit=(s,t)=>design({source,targets:t,scenarios,allowed_materials,
    candidates:[{id:'trial',stack:s}]}).evaluated[0]
  const initial=audit(stack,targets)
  check(initial.process_compatible,'Expected a feasible starting process')
  const bounds=layers.map(l=>l.bounds_nm.slice())
  const cases=[{},...scenarios].map(({relative=0,delta_nm=[]})=>{
    const scale=1+relative
    check(scale>0,'Positive deposition scales required')
    bounds.forEach((b,i)=>{
      const [lo,hi]=layers[i].bounds_nm, offset=delta_nm[i]??0
      // Leave a small inward margin for roundoff at transformed limits.
      const d=layers[i].thickness_nm
      b[0]=Math.max(b[0],Math.min(d,(lo-offset)/scale+1e-10))
      b[1]=Math.min(b[1],Math.max(d,(hi-offset)/scale-1e-10))
    })
    return {scale,delta_nm}
  })
  const specs=targets.map(t=>{
    check(t.quantity!=='A','Lossless refinement uses R or T')
    const total=t.samples.reduce((s,v)=>s+v.weight,0)
    const samples=t.samples.map(row=>({fn:slope(stack,row),weight:row.weight/total}))
    return {...t,samples,sign:t.weight*(t.direction==='max'?1:-1)}
  })
  let evaluations=0
  function evaluate(x) {
    evaluations++
    const terms=[]
    for (const {scale,delta_nm} of cases) {
      const d=x.map((v,j)=>v*scale+(delta_nm[j]??0))
      for (const t of specs) {
        const average=t.reduction==='mean'
        const mean={margin:0,g:new Float64Array(n)}
        for (const {fn,weight} of t.samples) {
          const {R,gradient}=fn(d)
          const margin=t.sign*((t.quantity==='R'?R:1-R)-t.limit)
          const factor=t.sign*(t.quantity==='R'?scale:-scale)
          if (average) {
            mean.margin+=weight*margin
            for (let i=0;i<n;i++) mean.g[i]+=weight*factor*gradient[i]
          } else {
            for (let i=0;i<n;i++) gradient[i]*=factor
            terms.push({margin,g:gradient})
          }
        }
        if (average) terms.push(mean)
      }
    }
    const score=terms.reduce((m,t)=>Math.min(m,t.margin),Infinity)
    const grad=new Float64Array(n)
    let total=0
    for (const t of terms) {
      const w=Math.exp((score-t.margin)/smoothing)
      total+=w
      for (let i=0;i<n;i++) grad[i]+=w*t.g[i]
    }
    const soft=score-smoothing*Math.log(total)
    check(Number.isFinite(soft),'Nonfinite search score')
    return {x,score,soft,gradient:grad.map(v=>v/total)}
  }
  let current=evaluate(layers.map(l=>l.thickness_nm)), best=current, step=step_nm
  const firstScore=current.score, trace=[]
  while (evaluations<max_evaluations && step>=1e-7) {
    const norm=Math.max(...current.gradient.map(Math.abs))
    if (!(norm>1e-14)) break
    const trial=current.x.map((x,i)=>Math.max(bounds[i][0],Math.min(bounds[i][1],
      x+step*current.gradient[i]/norm)))
    const next=evaluate(trial)
    if (next.score>best.score) best=next
    if (next.soft>current.soft) {
      current=next
      trace.push({evaluations,step_nm:step,score:next.score,soft:next.soft})
      step=Math.min(step_nm,step*1.4)
    } else step/=2
  }
  const result={...stack,layers:layers.map((l,i)=>({...l,thickness_nm:best.x[i]}))}
  const training=audit(result,targets)
  check(training.process_compatible && Math.abs(training.binding.score-best.score)<1e-8 &&
    Math.abs(initial.binding.score-firstScore)<1e-8,'Film audit disagrees with search')
  let quantized
  if (quantum_nm!==undefined) {
    check(Number.isFinite(quantum_nm) && quantum_nm>0,'Expected positive quantum')
    const ticks=bounds.map(([lo,hi],i)=>{
      const allowed=tick=>cases.every(({scale,delta_nm})=>{
        const d=tick*quantum_nm*scale+(delta_nm[i]??0)
        return d>=layers[i].bounds_nm[0] && d<=layers[i].bounds_nm[1]
      })
      let a=Math.ceil(lo/quantum_nm), b=Math.floor(hi/quantum_nm)
      if (allowed(a-1)) a--
      if (allowed(b+1)) b++
      check(Number.isSafeInteger(a) && Number.isSafeInteger(b) && a<=b,
        'No representable robust thickness tick')
      return Math.min(b,Math.max(a,Math.round(best.x[i]/quantum_nm)))
    })
    const discrete={...stack,layers:layers.map((l,i)=>({...l,thickness_nm:ticks[i]*quantum_nm}))}
    const checked=audit(discrete,targets)
    check(checked.process_compatible,'Tick failed process audit')
    quantized={stack:discrete,quantum_nm,ticks,training:checked,
      holdout:holdout_targets===undefined ? null : audit(discrete,holdout_targets)}
  }
  const holdout=holdout_targets===undefined ? null : audit(result,holdout_targets)
  return {status:evaluations===max_evaluations?'budget_exhausted':'stalled',
    source,initial,training,holdout,quantized,stack:result,evaluations,trace,smoothing}
}
