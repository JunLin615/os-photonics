"use strict"
const raw=require("./mueller.cjs")
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)
const matrix=x=>[0,4,8,12].map(i=>x.slice(i,i+4))
const row=o=>o.response.flatMap(x=>o.incident_W.map(y=>x*y))
function cone([t,...v]){
  const n=Math.hypot(...v)
  if(t>=n)return [t,...v]
  if(t<=-n)return [0,0,0,0]
  return [(n+t)/2,...v.map(x=>x*(n+t)/(2*n))]
}

module.exports=function physicalfit(q){
  const {observations,max_steps=2000,chi2_gap=.001}=q
  if(!(Number.isInteger(max_steps)&&max_steps>0&&max_steps<=10000&&
    Number.isFinite(chi2_gap)&&chi2_gap>0))throw Error("Invalid optimization budget")
  if(!Array.isArray(observations)||observations.length>4096)throw Error("Use up to 4096 readings")
  const original=raw(q)
  if(!original.matrix)return {original,status:"rank_deficient"}
  const fit=observations.filter(o=>o.split==="fit")
  const A=fit.map(o=>row(o).map(x=>x/o.sigma_W)),b=fit.map(o=>o.power_W/o.sigma_W)
  const zero=Array(16).fill(0)
  const G=zero.map((_,i)=>zero.map((_,j)=>A.reduce((s,v)=>s+v[i]*v[j],0)))
  const rhs=zero.map((_,i)=>A.reduce((s,v,j)=>s+v[i]*b[j],0))
  const L=Math.max(...G.map(r=>r.reduce((s,v)=>s+Math.abs(v),0)))
  if(!(L>0&&Number.isFinite(L)))throw Error("Unresolved weights")
  const grad=x=>G.map((r,i)=>(dot(r,x)-rhs[i])/L)
  const plus=(g,u)=>g.map((v,i)=>v+(u[i]??0))
  let x=raw.project(original.matrix.flat()),u=[0,0,0,0]
  let lower=0,best=null,steps=0
  function assess(){
    // PSD projection followed by positive scaling gives a feasible
    // witness even before primal-dual convergence.
    const y=x.map(v=>v/Math.max(1,x[0]+Math.hypot(...x.slice(1,4))))
    const cost=A.reduce((s,r,i)=>s+(dot(r,y)-b[i])**2,0)
    if(!best||cost<best.cost)best={cost,y}
    const g=grad(y)
    const min=raw.diagnose(matrix(plus(g,u)),1e-12).coherency_eigenvalues[3]
    const minorant=cost+2*L*(Math.min(0,4*min)-dot(g,y)-u[0])
    lower=Math.max(lower,minorant)
    return best.cost-lower<=chi2_gap
  }
  // Forward-backward primal-dual splitting. Dual cone multiplier on
  // M00 + norm(M01:M03) <= 1. The row selector has norm one.
  if(!assess())for(let i=1;i<=max_steps;i++){
    const z=plus(grad(x),u)
    const next=raw.project(x.map((v,j)=>v-.9*z[j]))
    u=cone(u.map((v,j)=>v+.5*(2*next[j]-x[j]-Number(j===0))))
    x=next;steps=i
    if((i%10===0||i===max_steps)&&assess())break
  }
  const M=matrix(best.y),physics=raw.diagnose(M,1e-10)
  const residuals=observations.map(o=>{
    const predicted_W=dot(row(o),best.y)
    return {id:o.id,split:o.split,predicted_W,z:(predicted_W-o.power_W)/o.sigma_W}
  })
  const held=residuals.filter(v=>v.split==="holdout")
  const holdout_chi2=held.length?held.reduce((s,v)=>s+v.z*v.z,0):null
  const gap=best.cost-lower
  if(![gap,best.cost,holdout_chi2??0].every(Number.isFinite)||physics.status!=="physical"||
     gap< -1e-8*Math.max(1,best.cost))throw Error("Numerically unresolved passive estimate")
  return {original,status:gap<=chi2_gap?"bounded":"budget",steps,matrix:M,physics,
    fit_chi2:best.cost,lower_chi2:Math.min(lower,best.cost),
    excess_chi2:best.cost-original.fit_chi2,holdout_chi2,residuals}
}
