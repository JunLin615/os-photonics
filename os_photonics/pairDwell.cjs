'use strict'
// Closest point of a two-channel residual polygon. A support query
// assigns surplus exposure time in order of projected per-tick costs.
const dot=(p,q)=>p[0]*q[0]+p[1]*q[1]
const sub=(p,q)=>[p[0]-q[0],p[1]-q[1]]
const cross=(p,q)=>p[0]*q[1]-p[1]*q[0]
function closest(vertices) {
  if(vertices.length===3) {
    const [a,b,c]=vertices.map(v=>v.r)
    const w=[cross(b,c),cross(c,a),cross(a,b)]
    const total=w[0]+w[1]+w[2]
    if(total&&w.every(x=>x/total>=0))return {vertices,weights:w.map(x=>x/total),p:[0,0]}
  }
  let best
  for(let i=0;i<vertices.length;i++)for(let j=i;j<vertices.length;j++) {
    const a=vertices[i],b=vertices[j],v=sub(b.r,a.r),den=dot(v,v)
    const t=den?Math.min(1,Math.max(0,-dot(v,a.r)/den)):0
    const p=a.r.map((x,d)=>x+t*v[d])
    if(!best||dot(p,p)<dot(best.p,best.p))
      best=t===0||t===1?{vertices:[t?b:a],weights:[1],p:t?b.r:a.r}:
        {vertices:[a,b],weights:[1-t,t],p}
  }
  return best
}

module.exports=function paired(channels,i,j,dt,h,rate) {
  const n=j-i,lo=h/rate[1],hi=h/rate[0]
  const means=channels.map(([,table])=>Array.from({length:n},(_,k)=>(table[i+k]+table[i+k+1])/2))
  const integrate=x=>means.map(row=>row.reduce((s,v,k)=>s+v*x[k],0)/dt)
  const residual=y=>y.map((v,d)=>(v-channels[d][0].value)/channels[d][0].sigma)
  function vertex(p) {
    const costs=means[0].map((v,k)=>p[0]*v/channels[0][0].sigma+p[1]*means[1][k]/channels[1][0].sigma)
    const order=costs.map((_,k)=>k).sort((a,b)=>costs[a]-costs[b])
    const x=order.map(()=>lo)
    let remaining=dt-n*lo
    for(const k of order) {
      const extra=Math.min(hi-lo,Math.max(0,remaining))
      x[k]+=extra
      remaining-=extra
    }
    if(Math.abs(remaining)>1e-9*dt)throw Error("Unresolved paired durations")
    return {x,r:residual(integrate(x))}
  }
  let group=[vertex([1,0])]
  for(let step=1;step<=64;step++) {
    const {vertices,weights}=closest(group)
    const seconds_per_tick=vertices[0].x.map((_,k)=>vertices.reduce((s,a,i)=>s+weights[i]*a.x[k],0))
    const predictions=integrate(seconds_per_tick),r=residual(predictions)
    const next=vertex(r)
    const gap=Math.min(dot(r,r),Math.max(0,2*dot(r,sub(r,next.r))))
    if(Number.isFinite(gap)&&gap<=1e-8*(1+dot(r,r)))
      return {seconds_per_tick,predictions,ids:channels.map(([o])=>o.id),gap_chi2:gap,steps:step}
    if(vertices.length===3)break
    group=vertices.concat(next)
  }
  throw Error("Unresolved two-channel dwell projection")
}
