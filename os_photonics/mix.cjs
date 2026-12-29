"use strict"
// Maximize coefficients dot F subject to F[v]-F[u] <= c.
// A nonnegative flow of cost c per unit bounds the maximum whenever
// its net inflow equals the coefficients. Used arcs become tight.
module.exports=function extremum(knots,edges,initial,coefficients){
  const n=knots.length,P=initial.slice(),balance=coefficients.slice()
  const graph=knots.map(()=>[]),span=knots.at(-1)-knots[0]
  const arcs=edges.map(([u,v,c])=>{
    const a={u,v,c,cap:Infinity},b={u:v,v:u,c:-c,cap:0}
    a.reverse=b;b.reverse=a
    graph[u].push(a);graph[v].push(b)
    return a
  })
  const eps=Math.max(...balance.map(Math.abs))*1e-14
  let iterations=0
  for(;;){
    const start=balance.findIndex(x=>x< -eps)
    if(start<0||!balance.some(x=>x>eps))break
    if(++iterations>8*n*n)throw Error("Spectral flow iteration limit")
    const d=Array(n).fill(Infinity),parent=Array(n),used=Array(n).fill(false)
    d[start]=0
    let end=-1
    for(let k=0;k<n;k++){
      let i=-1
      for(let j=0;j<n;j++)if(!used[j]&&(i<0||d[j]<d[i]))i=j
      used[i]=true
      if(end<0&&balance[i]>eps)end=i
      for(const a of graph[i]){
        if(used[a.v]||a.cap<=0)continue
        const cost=a.c+P[i]-P[a.v]
        if(cost< -1e-10*span)throw Error("Spectral potentials lost feasibility")
        const value=d[i]+Math.max(0,cost)
        if(value<d[a.v]){d[a.v]=value;parent[a.v]=a}
      }
    }
    let amount=Math.min(-balance[start],balance[end])
    for(let j=end;j!==start;j=parent[j].u)amount=Math.min(amount,parent[j].cap)
    for(let j=end;j!==start;j=parent[j].u){
      const a=parent[j]
      a.cap-=amount;a.reverse.cap+=amount
    }
    balance[start]+=amount;balance[end]-=amount
    for(let j=0;j<n;j++)P[j]+=d[j]
    const zero=P[0]
    for(let j=0;j<n;j++)P[j]-=zero
  }
  const residual=coefficients.slice()
  let dual=0,violation=0
  for(const a of arcs){
    const flow=a.reverse.cap
    dual+=a.c*flow
    residual[a.u]+=flow;residual[a.v]-=flow
    violation=Math.max(violation,P[a.v]-P[a.u]-a.c)
  }
  // With F[0]=0 every feasible potential is in [0,span].
  dual+=span*residual.reduce((s,x)=>s+Math.max(0,x),0)
  const primal=P.reduce((s,x,i)=>s+x*coefficients[i],0)
  const segment_T=P.slice(1).map((x,i)=>(x-P[i])/(knots[i+1]-knots[i]))
  return {dual,primal,segment_T,iterations,violation_nm:violation}
}
