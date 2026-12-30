'use strict'
const check=(ok,msg)=>{if(!ok) throw Error(msg)}
const integral=(flow,C)=>flow.reduce((v,row,i)=>v+row.reduce((s,x,j)=>s+x*C[i][j],0),0)

module.exports=function condition(monitor,M,C,base,solve) {
  const {source,range,quantity,wavelength_nm}=monitor
  check(typeof source==='string'&&source.trim()&&['R','T','A'].includes(quantity)&&
    Number.isFinite(wavelength_nm)&&wavelength_nm>0&&Array.isArray(range)&&range.length===2&&
    range.every(Number.isFinite)&&0<=range[0]&&range[0]<=range[1]&&range[1]<=1,
    'Invalid monitor specification')
  const [low,high]=range
  const first=solve(M,1),last=solve(M,-1)
  const info={source,quantity,wavelength_nm,range,monitor_response:M,
    attainable:[first.value,last.value]}
  if(first.dual>high+1e-10||last.dual<low-1e-10)return {...info,status:'incompatible'}
  if(first.value>high+1e-12||last.value<low-1e-12)return {...info,status:'unresolved'}

  // Optimize on the convex hull in (monitor, target) space. If the free
  // optimum misses the strip, continuity places an optimum on its near edge.
  function endpoint(free,sign) {
    const point=({flow})=>({flow,x:integral(flow,M),y:integral(flow,C)})
    let a=point(free)
    if(a.x>=low-1e-12&&a.x<=high+1e-12)
      return {...a,dual:free.dual,multiplier:0,sites:free.sites,rays:free.rays}
    const below=a.x<low,target=below?low:high
    let b=point(below?last:first)
    for(let step=0;step<40;step++) {
      const slope=(b.y-a.y)/(b.x-a.x)
      if(!Number.isFinite(slope)||Math.abs(slope)>1e4) return null
      const cost=C.map((r,i)=>r.map((c,j)=>c-slope*M[i][j]))
      const support=solve(cost,sign)
      const t=Math.max(0,Math.min(1,(target-a.x)/(b.x-a.x)))
      const flow=a.flow.map((row,i)=>row.map((v,j)=>v*(1-t)+t*b.flow[i][j]))
      const trial=point({flow})
      const dual=support.dual+slope*(sign*slope>=0?low:high)
      if(Math.abs(trial.y-dual)<1e-9&&Math.abs(trial.x-target)<=2e-12)
        return {...trial,dual,multiplier:slope,sites:support.sites,rays:support.rays}
      const next=point(support)
      if((next.x<target)===below) a=next
      else b=next
    }
    return null
  }
  const minimum=endpoint(base.minimum,1),maximum=endpoint(base.maximum,-1)
  if(!minimum||!maximum) return {...info,status:'unresolved'}
  return {...info,status:'bounded',minimum,maximum,
    target_range:[Math.max(0,minimum.dual-1e-9),Math.min(1,maximum.dual+1e-9)]}
}
