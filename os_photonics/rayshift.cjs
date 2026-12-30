'use strict'

// Site and ray offsets integrate to the same value for both flows.
// Find a small residual oscillation by bipartite difference constraints.
function oscillation(C,S) {
  const m=C.length,N=m+C[0].length
  const edges=[]
  C.forEach((row,i)=>row.forEach((cost,j)=>{
    if(S[i][j])edges.push([i,m+j,cost],[m+j,i,-cost])
  }))
  let low=0,high=2,best=Array(N).fill(0)
  for(let iteration=0;iteration<36;iteration++) {
    const radius=(low+high)/2
    const d=Array(N).fill(0)
    let changed
    for(let i=0;i<N;i++) {
      changed=false
      for(const [a,b,c] of edges) if(d[b]>d[a]+c+radius+1e-14) {
        d[b]=d[a]+c+radius
        changed=true
      }
      if(!changed) break
    }
    if(changed) low=radius
    else {high=radius;best=d}
  }
  const residual=edges.filter(([i])=>i<m).map(([i,j,c])=>c+best[i]-best[j])
  return {sites:best.slice(0,m).map(x=>-x),rays:best.slice(m),
    span:Math.max(...residual)-Math.min(...residual)+1e-12}
}

module.exports=function shift(tv,C,S,base,shared) {
  if(!Number.isFinite(tv)||tv<0||tv>1)throw Error('Invalid total variation limit')
  if(shared.status!=='bounded')return {status:shared.status}
  const residual=oscillation(C,S)
  const error=tv*residual.span
  const [l,h]=shared.target_range
  const range=[Math.max(base.range[0],l-error),Math.min(base.range[1],h+error)]
  function example(key) {
    const monitor=shared[key].flow,free=base[key].flow
    let distance=0
    monitor.forEach((r,i)=>r.forEach((v,j)=>{distance+=Math.abs(v-free[i][j])/2}))
    const fraction=distance?Math.min(1,tv/distance):0
    let value=0
    const target=monitor.map((r,i)=>r.map((v,j)=>{
      const mass=v+fraction*(free[i][j]-v)
      value+=mass*C[i][j]
      return mass
    }))
    return {target,monitor,value,tv:fraction*distance}
  }
  return {status:'outer',max_tv:tv,residual,range,lower_example:example('minimum'),
    upper_example:example('maximum')}
}
