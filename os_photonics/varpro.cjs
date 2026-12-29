'use strict'
// Damped least squares on bounded, unit-scaled nonlinear coordinates.
// Each residual evaluation solves for passive line strengths anew.
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)
const check=(v,m)=>{if(!v) throw new RangeError(m)}
function step(J,residual,damping) {
  const L=J.map(a=>J.map(b=>dot(a,b)))
  const rhs=J.map(a=>-dot(a,residual))
  for(let i=0;i<L.length;i++) {
    const row=L[i]
    row[i]+=damping*Math.max(1,row[i])
    for(let j=0;j<=i;j++) {
      for(let k=0;k<j;k++) row[j]-=row[k]*L[j][k]
      row[j]=j===i?Math.sqrt(row[j]):row[j]/L[j][j]
    }
    for(let j=0;j<i;j++) rhs[i]-=row[j]*rhs[j]
    rhs[i]/=row[i]
  }
  for(let i=L.length-1;i>=0;i--) {
    for(let j=i+1;j<L.length;j++) rhs[i]-=L[j][i]*rhs[j]
    rhs[i]/=L[i][i]
  }
  check(rhs.every(Number.isFinite),'Unresolved damped step')
  return rhs
}

module.exports=function search(profile,options,lines,epsilon,fit) {
  const {max_iterations=30,parameters}=options
  const d=parameters?.length
  check(Array.isArray(parameters)&&d>=1&&d<=2*lines.length+1&&
    Number.isInteger(max_iterations)&&max_iterations>=1&&max_iterations<=100&&
    2*fit.length>lines.length+d&&
    max_iterations*(2*d+8)*fit.length*2**lines.length*lines.length**2<=2e7,
    'Require sufficient fit data, parameter list and bounded search budget')
  const seen=new Set()
  const initial=parameters.map(({field,line,range})=>{
    const id=field+'/'+line
    const target=field==='epsilon_inf'?line===undefined:
      ['resonance_nm','gamma_over_omega0'].includes(field)&&Number.isInteger(line)&&line>=0&&line<lines.length
    check(target&&!seen.has(id)&&Array.isArray(range)&&range.length===2&&
      range.every(Number.isFinite)&&range[0]>0&&range[0]<range[1],'Invalid or repeated coordinate')
    seen.add(id)
    const v=field==='epsilon_inf'?epsilon:lines[line][field]
    check(v>=range[0]&&v<=range[1],'Initial parameter outside search interval')
    return (v-range[0])/(range[1]-range[0])
  })
  let evaluations=0
  function at(x) {
    const model=lines.map(l=>({...l}))
    let background=epsilon
    parameters.forEach(({field,line,range:[a,b]},i)=>{
      const v=a+x[i]*(b-a)
      if(field==='epsilon_inf') background=v
      else model[line][field]=v
    })
    evaluations++
    const result=profile(model,background,fit)
    return result&&{...result,x,lines:model,epsilon_inf:background}
  }
  let current=at(initial)
  if(!current) return null
  const history=[current.best.chi2]
  let damping=.001,status='iteration_limit'
  for(let i=0;i<max_iterations;i++) {
    const J=[]
    for(let j=0;j<d;j++) {
      const l=current.x.slice(),r=l.slice()
      l[j]=Math.max(0,l[j]-1e-5)
      r[j]=Math.min(1,r[j]+1e-5)
      const a=at(l),b=at(r)
      if(!a||!b) return null
      J.push(a.residual.map((v,k)=>(b.residual[k]-v)/(r[j]-l[j])))
    }
    let next=null
    for(let trial=0;trial<8;trial++) {
      const dx=step(J,current.residual,damping)
      const x=current.x.map((v,j)=>Math.max(0,Math.min(1,v+dx[j])))
      const candidate=at(x)
      if(candidate&&candidate.best.chi2<current.best.chi2) {
        next=candidate
        damping=Math.max(1e-12,damping/3)
        break
      }
      damping*=10
    }
    if(!next) {status='stalled';break}
    const change=Math.max(...current.x.map((v,j)=>Math.abs(next.x[j]-v)))
    current=next
    history.push(current.best.chi2)
    if(change<1e-8) {status='small_step';break}
  }
  return {...current,search:{status,evaluations,history,parameters,
    bound_indices:current.x.flatMap((v,j)=>v===0||v===1?[j]:[]),
    inactive_lines:current.best.strength.flatMap((v,j)=>v===0?[j]:[])}}
}
