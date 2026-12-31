'use strict'
const processCase=require('./process_case.cjs')
const design=require('./design.cjs')
const slope=require('./slope.cjs')
const lossSlope=require('./lossslope.cjs')
const {indexAt}=require('./materials.cjs')
function compile(stack,row,quantity) {
  if (stack.substrate_thickness_nm!==undefined) return require('./plateslope.cjs')(stack,row,quantity)
  const w=row.wavelength_nm
  const sx=indexAt(stack.incident_n??1,w)[0]*Math.sin(row.angle_deg*Math.PI/180)
  if (quantity==='A'||[...stack.layers.map(l=>l.n),stack.substrate_n].some(m=>{
    const [n,k]=indexAt(m,w)
    return k!==0 || n*n-sx*sx<=1e-12
  })) return lossSlope(stack,row,quantity)
  const fast=slope(stack,row)
  return d=>{
    const {R,gradient}=fast(d)
    if (quantity==='T') for (let i=0;i<gradient.length;i++) gradient[i]*=-1
    return {value:quantity==='T'?1-R:R,gradient}
  }
}
const check=(ok,msg)=>{ if (!ok) throw new RangeError(msg) }

// Limited-memory inverse curvature for the negative soft objective.
// Use projected gradient if curvature suggests a non-ascent direction.
function precondition(here,history,bounds) {
  const project=(v,i)=>((here.x[i]===bounds[i][0] && v<0) ||
    (here.x[i]===bounds[i][1] && v>0))?0:v
  const gradient=here.gradient.map(project), d=gradient.slice(), alpha=[]
  if (!history.length) return gradient
  for (let j=history.length-1;j>=0;j--) {
    const {s,y,sy}=history[j]
    alpha[j]=dot(s,d)/sy
    for (let i=0;i<d.length;i++) d[i]-=alpha[j]*y[i]
  }
  const {sy,y}=history.at(-1)
  const scale=sy/dot(y,y)
  for (let i=0;i<d.length;i++) d[i]*=scale
  for (let j=0;j<history.length;j++) {
    const {s,y,sy}=history[j]
    const a=alpha[j]-dot(y,d)/sy
    for (let i=0;i<d.length;i++) d[i]+=a*s[i]
  }
  const direction=d.map(project)
  return dot(direction,here.gradient)>0 ? direction : gradient
}
function dot(a,b) { return a.reduce((v,x,i)=>v+x*b[i],0) }

function refine({stack,source,targets,scenarios=[],allowed_materials,
  memory=0,quantum_nm,max_evaluations=100,smoothing=0.002,step_nm=2,holdout_targets}) {
  check(Number.isInteger(memory) && memory>=0 && memory<=32,'Expected memory 0 to 32')
  const plate=stack.substrate_thickness_nm!==undefined
  const history=[]
  const layers=stack.layers.concat(stack.back_layers??[]), n=layers.length
  function assemble(x) {
    const all=layers.map((l,i)=>({...l,thickness_nm:x[i]}))
    return plate?{...stack,layers:all.slice(0,stack.layers.length),back_layers:all.slice(stack.layers.length)}
      :{...stack,layers:all}
  }
  check(n>0 && Number.isInteger(max_evaluations) && max_evaluations>=1 &&
    Number.isFinite(smoothing) && smoothing>=1e-8 && Number.isFinite(step_nm) && step_nm>0 &&
    targets.reduce((s,t)=>s+t.samples.length,0)*n*(1+scenarios.length)*max_evaluations<=5e6,
    'Invalid refinement controls or budget exceeded')
  const audit=(s,t)=>design({source,targets:t,scenarios,allowed_materials,
    candidates:[{id:'trial',stack:s}]}).evaluated[0]
  const initial=audit(stack,targets)
  check(initial.process_compatible,'Expected a feasible starting process')
  const bounds=layers.map(l=>l.bounds_nm.slice())
  const cases=[{},...scenarios].map(scenario=>{
    const c=processCase(layers,scenario)
    check(c.scale.every(v=>Number.isFinite(v)&&v>0),'Positive deposition scales required')
    bounds.forEach((b,i)=>{
      const [lo,hi]=layers[i].bounds_nm, offset=c.offsets[i], scale=c.scale[i]
      // Leave a small inward margin for roundoff at transformed limits.
      const d=layers[i].thickness_nm
      b[0]=Math.max(b[0],Math.min(d,(lo-offset)/scale+1e-10))
      b[1]=Math.min(b[1],Math.max(d,(hi-offset)/scale-1e-10))
    })
    return c
  })
  const specs=targets.map(t=>{
    const total=t.samples.reduce((s,v)=>s+v.weight,0)
    const samples=t.samples.map(row=>({fn:compile(stack,row,t.quantity),weight:row.weight/total}))
    return {...t,samples,sign:t.weight*(t.direction==='max'?1:-1)}
  })
  let evaluations=0
  function evaluate(x) {
    evaluations++
    const terms=[]
    for (const {scale,deposit} of cases) {
      const d=x.map(deposit)
      for (const t of specs) {
        const average=t.reduction==='mean'
        const mean={margin:0,g:new Float64Array(n)}
        for (const {fn,weight} of t.samples) {
          const {value,gradient}=fn(d)
          const margin=t.sign*(value-t.limit)
          if (average) {
            mean.margin+=weight*margin
            for (let i=0;i<n;i++) mean.g[i]+=weight*t.sign*scale[i]*gradient[i]
          } else {
            for (let i=0;i<n;i++) gradient[i]*=t.sign*scale[i]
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
    const direction=memory?precondition(current,history,bounds):current.gradient
    const norm=Math.max(...direction.map(Math.abs))
    if (!(norm>1e-14)) break
    const trial=current.x.map((x,i)=>Math.max(bounds[i][0],Math.min(bounds[i][1],
      x+step*direction[i]/norm)))
    const next=evaluate(trial)
    if (next.score>best.score) best=next
    if (next.soft>current.soft) {
      if (memory) {
        const s=trial.map((v,i)=>v-current.x[i])
        const y=current.gradient.map((v,i)=>v-next.gradient[i])
        const sy=dot(s,y)
        if (sy>1e-10*Math.sqrt(dot(s,s)*dot(y,y))) {
          history.push({s,y,sy})
          if (history.length>memory) history.shift()
        }
      }
      current=next
      trace.push({evaluations,step_nm:step,score:next.score,soft:next.soft})
      step=Math.min(step_nm,step*1.4)
    } else step/=2
  }
  const result=assemble(best.x)
  const training=audit(result,targets)
  check(training.process_compatible && Math.abs(training.binding.score-best.score)<1e-8 &&
    Math.abs(initial.binding.score-firstScore)<1e-8,'Film audit disagrees with search')
  let quantized
  if (quantum_nm!==undefined) {
    check(Number.isFinite(quantum_nm) && quantum_nm>0,'Expected positive quantum')
    const ticks=bounds.map(([lo,hi],i)=>{
      const allowed=tick=>cases.every(({deposit})=>{
        const d=deposit(tick*quantum_nm,i)
        return d>=layers[i].bounds_nm[0] && d<=layers[i].bounds_nm[1]
      })
      let a=Math.ceil(lo/quantum_nm), b=Math.floor(hi/quantum_nm)
      if (allowed(a-1)) a--
      if (allowed(b+1)) b++
      check(Number.isSafeInteger(a) && Number.isSafeInteger(b) && a<=b,
        'No representable robust thickness tick')
      return Math.min(b,Math.max(a,Math.round(best.x[i]/quantum_nm)))
    })
    const discrete=assemble(ticks.map(t=>t*quantum_nm))
    const checked=audit(discrete,targets)
    check(checked.process_compatible,'Tick failed process audit')
    quantized={stack:discrete,quantum_nm,ticks,training:checked,
      holdout:holdout_targets===undefined ? null : audit(discrete,holdout_targets)}
  }
  const holdout=holdout_targets===undefined ? null : audit(result,holdout_targets)
  return {status:evaluations===max_evaluations?'budget_exhausted':'stalled',
    source,memory,initial,training,holdout,quantized,stack:result,evaluations,trace,smoothing}
}

module.exports=input=>{
  const {export_cases=false,source,targets,allowed_materials}=input
  check(typeof export_cases==='boolean','expected boolean export_cases')
  const result=input.exchange===undefined?refine(input):
    require('./exchange.cjs')(input,refine,compile)
  if (export_cases) {
    const stack=result.quantized?.stack??result.stack
    result.products=design({source,targets,allowed_materials,export_cases,
      scenarios:result.scenarios??input.scenarios,candidates:[{id:'selected',stack}]}).products
  }
  return result
}
