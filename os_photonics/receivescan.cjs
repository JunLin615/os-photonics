"use strict"
// Translate only the receiver focus. The incident field and induced
// dipoles are independent of this displacement.
module.exports=function scan(spec,terms,power_W){
  const {half_span_nm:span,atol_W:tol,max_intervals:limit=256}=spec??{}
  if(!Array.isArray(span)||span.length!==3||!span.every(Number.isFinite)||
    !(Math.hypot(...span)>0&&Number.isFinite(tol)&&tol>0&&
      Number.isInteger(limit)&&limit>=1&&limit<=2048&&terms.length*limit<=2e6))
    throw Error("Use finite receive displacement, watt tolerance and bounded search")
  let total=0,first=0
  for(const [x,y,b] of terms){
    if(!Number.isFinite(b)||Math.abs(b)>1e7)throw Error("Unresolved translation phase")
    const a=Math.hypot(x,y)
    total+=a
    first+=a*b
  }
  const center=total?first/total:0
  const curvature=2*power_W*total*terms.reduce((s,[x,y,b])=>
    s+Math.hypot(x,y)*(b-center)**2,0)
  if(!Number.isFinite(curvature))throw Error("Unresolved curvature")
  function at(t){
    let real=0,imag=0
    for(const [x,y,b] of terms){
      const c=Math.cos(b*t),s=Math.sin(b*t)
      real+=c*x-s*y
      imag+=s*x+c*y
    }
    return {t,power_W:power_W*(real*real+imag*imag),amplitude:[real,imag]}
  }
  const left=at(-1),right=at(1)
  let lo=left.power_W<right.power_W?left:right,hi=lo===left?right:left
  const cells=[]
  function add(a,b){
    const allowance=curvature*(b.t-a.t)**2/8
    cells.push({a,b,min:Math.max(0,Math.min(a.power_W,b.power_W)-allowance),
      max:Math.max(a.power_W,b.power_W)+allowance})
  }
  add(left,right)
  for(;;){
    let lower=lo.power_W,upper=hi.power_W,worst=-1,index
    cells.forEach(({min,max},i)=>{
      lower=Math.min(lower,min)
      upper=Math.max(upper,max)
      const gap=Math.max(lo.power_W-min,max-hi.power_W)
      if(gap>worst){worst=gap;index=i}
    })
    const {a,b}=cells[index],mid=(a.t+b.t)/2
    if(worst<=tol||cells.length===limit||!(a.t<mid&&mid<b.t))
      return {status:worst<=tol?"bounded_grid":"unresolved",half_span_nm:span,atol_W:tol,
        intervals:cells.length,curvature_W:curvature,minimum_W:[lower,lo.power_W],
        maximum_W:[hi.power_W,upper],minimum:lo,maximum:hi}
    const m=at(mid)
    if(m.power_W<lo.power_W)lo=m
    if(m.power_W>hi.power_W)hi=m
    cells[index]=cells.at(-1)
    cells.pop()
    add(a,m);add(m,b)
  }
}
