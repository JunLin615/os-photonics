'use strict'
const check=(ok,s)=>{if(!ok)throw new RangeError(s)}
const sum=a=>a.reduce((s,x)=>s+x,0)
const dot=(a,b)=>sum(a.map((x,i)=>x*b[i]))

// Row nodes are coating sites. Column nodes are optical samples.
// Send power by a shortest residual path, undoing prior assignments as needed.
function minimize(C,p,q,allowed,sign) {
  const m=p.length,n=q.length,N=m+n
  const x=p.slice(),y=q.slice(),flow=p.map(()=>q.map(()=>0))
  function paths(d) {
    const parent=Array(N).fill(-1)
    function edge(i,j,c) {
      if(d[i]+c<d[j]-1e-14) {
        d[j]=d[i]+c
        parent[j]=i
        return true
      }
      return false
    }
    for(let round=0;round<N;round++) {
      let changed=false
      for(let i=0;i<m;i++) for(let j=0;j<n;j++) if(allowed[i][j]) {
        const c=sign*C[i][j]
        if(edge(i,m+j,c)) changed=true
        if(flow[i][j]>0&&edge(m+j,i,-c)) changed=true
      }
      if(!changed) return parent
    }
    throw Error('Unresolved transport cycle')
  }
  for(let step=0;sum(x)>1e-13;step++) {
    check(step<4*N*N,'Transport budget exhausted')
    const d=x.map(v=>v>0?0:Infinity).concat(y.map(()=>Infinity))
    const parent=paths(d)
    let best=Infinity,end=-1
    y.forEach((v,j)=>{if(v>0&&d[m+j]<best){end=j;best=d[m+j]}})
    check(end>=0,'Incompatible site and ray support')
    let node=m+end,amount=y[end]
    const path=[]
    while(parent[node]>=0) {
      check(path.length<N,'Unresolved transport path')
      const prev=parent[node]
      if(node<m) amount=Math.min(amount,flow[node][prev-m])
      path.push([prev,node])
      node=prev
    }
    amount=Math.min(amount,x[node])
    check(amount>0,'Unresolved transport amount')
    for(const [a,b] of path) {
      if(a<m) flow[a][b-m]+=amount
      else flow[b][a-m]-=amount
    }
    x[node]-=amount
    y[end]-=amount
  }
  // Shortest potentials on the final residual network yield a dual witness.
  const d=Array(N).fill(0)
  paths(d)
  const v=d.slice(m)
  const u=C.map((row,i)=>Math.min(...row.map((c,j)=>allowed[i][j]?sign*c-v[j]:Infinity)))
  const dual=dot(u,p)+dot(v,q)
  const value=sum(flow.map((r,i)=>dot(r,C[i])))
  const residual=sum(flow.map((r,i)=>Math.abs(sum(r)-p[i])))+
    sum(q.map((a,j)=>Math.abs(a-sum(flow.map(r=>r[j])))))
  check(residual<=1e-11&&Math.abs(sign*value-dual)<1e-10,'Unresolved transport gap')
  return {value,flow,residual,dual:sign*dual,sites:u.map(a=>sign*a),rays:v.map(a=>sign*a)}
}

module.exports=function transport({source,quantity,allowed,monitor},p,q,C,M,points) {
  check(typeof source==='string'&&source.trim()&&['R','T','A'].includes(quantity),
    'Specify transport source and quantity')
  check([...p,...q].every(x=>x>1e-12),'Unresolved marginal fraction')
  const support=allowed===undefined?p.map(()=>q.map(()=>true)):allowed
  check(Array.isArray(support)&&support.length===p.length&&support.every(row=>
    Array.isArray(row)&&row.length===q.length&&row.some(Boolean)&&row.every(a=>typeof a==='boolean'))&&
    q.every((_,j)=>support.some(r=>r[j])),'Invalid transport support')
  const minimum=minimize(C,p,q,support,1),maximum=minimize(C,p,q,support,-1)
  const result={source,quantity,site_fractions:p,ray_fractions:q,response:C,minimum,maximum,
    range:[Math.max(0,minimum.dual-1e-10),Math.min(1,maximum.dual+1e-10)]}
  if(monitor?.tiles?.offset_x_mm!==undefined||monitor?.tiles?.offset_y_mm!==undefined) {
    result.conditioned=require('./rayoffset.cjs')(monitor,M,C,result,
      (cost,sign)=>minimize(cost,p,q,support,sign),points)
    return result
  }
  if(monitor?.tiles!==undefined) {
    result.tiles=require('./raytiles.cjs')(monitor.tiles,points,M)
    M=result.tiles.response
  }
  if(monitor!==undefined) result.conditioned=require('./raycondition.cjs')(
    monitor,M,C,result,(cost,sign)=>minimize(cost,p,q,support,sign))
  if(monitor?.max_tv!==undefined) {
    result.registration=require('./rayshift.cjs')(monitor.max_tv,C,support,result,result.conditioned)
  }
  return result
}
