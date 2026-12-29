"use strict"

// Threshold variables z_ik = (bin_i >= k) form a closed subset.
// Every finite unary cost is a sum of signed threshold increments.
function minimize(costs,reach){
  const n=costs.length,b=costs[0].length
  const S=n*(b-1),T=S+1
  if(S>2400||n*S>60000)throw Error("Reduce beam sites or scale bins")
  const graph=Array.from({length:T+1},()=>[])
  const node=(i,k)=>i*(b-1)+k-1
  const connect=(i,j,c)=>{
    const a={j,c},r={j:i,c:0}
    a.reverse=r;r.reverse=a
    graph[i].push(a);graph[j].push(r)
  }
  let offset=0
  const hard=4*(S+n+1)
  for(let i=0;i<n;i++){
    const row=costs[i]
    offset+=row[0]
    for(let k=1;k<b;k++){
      const v=node(i,k),d=row[k]-row[k-1]
      if(d>0)connect(v,T,d)
      if(d<0){connect(S,v,-d);offset+=d}
      if(k>1)connect(v,v-1,hard)
      for(let j=0;j<n;j++)if(i!==j){
        const lower=reach[i][j][k]
        if(lower>0)connect(v,node(j,lower),hard)
      }
    }
  }
  const level=new Int32Array(T+1),cursor=new Int32Array(T+1)
  function build(){
    level.fill(-1);level[S]=0
    const queue=[S]
    for(const i of queue)for(const e of graph[i])if(e.c>0&&level[e.j]<0){
      level[e.j]=level[i]+1
      queue.push(e.j)
    }
    return level[T]>=0
  }
  function send(i,amount){
    if(i===T)return amount
    while(cursor[i]<graph[i].length){
      const e=graph[i][cursor[i]]
      if(e.c>0&&level[e.j]===level[i]+1){
        const sent=send(e.j,Math.min(amount,e.c))
        if(sent>0){e.c-=sent;e.reverse.c+=sent;return sent}
      }
      cursor[i]++
    }
    return 0
  }
  let flow=0
  while(build()){
    cursor.fill(0)
    for(let v;(v=send(S,hard))>0;)flow+=v
  }
  const bins=costs.map((_,i)=>{
    let k=0
    while(k+1<b&&level[node(i,k+1)]>=0)k++
    return k
  })
  const value=bins.reduce((s,k,i)=>s+costs[i][k],0)
  if(Math.abs(value-offset-flow)>1e-8)throw Error("Scale cut residual")
  return {value,bins}
}

module.exports=function beam(positions,grid,slope,{rays,uncovered_W=0}){
  if(!Array.isArray(rays)||!rays.length||!Number.isFinite(uncovered_W)||uncovered_W<0)
    throw Error("Expected beam rays and nonnegative uncovered watts")
  const probes=new Map()
  const n=positions.length,b=grid.length-1
  if(n*(b-1)>2400||n*n*(b-1)>60000)throw Error("Reduce beam sites or scale bins")
  positions.forEach((p,i)=>p.rows.forEach(o=>{if(o.split==="probe")probes.set(o.id,{i,...o})}))
  const watts=rays.reduce((s,r)=>s+r.power_W,0)
  if(!Number.isFinite(watts+uncovered_W)||watts<=0)throw Error("Require positive finite covered watts")
  const low=positions.map(()=>Array(b).fill(0)),high=low.map(r=>r.slice())
  for(const {id,power_W} of rays){
    const ray=probes.get(id)
    if(!ray||!Number.isFinite(power_W)||power_W<=0)throw Error("Expected probe id and positive watts")
    ray.ranges.forEach(([l,h],k)=>{
      low[ray.i][k]+=l*power_W/watts
      high[ray.i][k]+=(1-h)*power_W/watts
    })
  }
  // If center i reaches the left edge of bin k, j must reach
  // a bin whose upper edge plus the allowed slope reaches that edge.
  const reach=positions.map(p=>positions.map(q=>{
    const d=Math.hypot(...p.xy_mm.map((x,i)=>x-q.xy_mm[i]))
    const delta=(slope===0?0:d*slope)+16*Number.EPSILON*grid.at(-1)
    let j=0
    return p.active.map((_,k)=>{
      while(j+1<b&&grid[j+1]<grid[k]-delta)j++
      return j
    })
  }))
  function solve(costs){
    const allowed=costs.map((row,i)=>row.map((v,k)=>positions[i].active[k]?v:2))
    const independent=allowed.reduce((s,r)=>s+Math.min(...r),0)
    const out=minimize(allowed,reach)
    return {...out,independent}
  }
  const a=solve(low),c=solve(high)
  if(a.value>1.5||c.value>1.5)return {status:"excluded"}
  const outward=(l,h)=>[Math.max(0,l-1e-9)*watts,Math.min(1,1-h+1e-9)*watts+uncovered_W]
  return {status:"outer",incident_W:watts+uncovered_W,uncovered_W,
    independent_W:outward(a.independent,c.independent),selected_W:outward(a.value,c.value),
    minimum_bins:a.bins,maximum_bins:c.bins}
}
