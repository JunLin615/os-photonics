"use strict"
// On a unit cell use mass p and centered moment u = integral (2x-1) T.
// The exact passive region is |u| <= p(1-p). Every pair is realized
// by a single interval of length p with center (1+u/p)/2.
module.exports=function joint(axis,target,forms,rows,bounds){
  const n=target.length
  if(n*(rows.length+1)>256)throw Error("Reduce joint moment grid")
  function slab(curve,l,h){
    const w=curve.flatMap(([a,b])=>[(a+b)/2,(b-a)/2])
    const norm=w.reduce((s,v)=>s+v*v,0)
    return x=>{
      let z=0
      for(let i=0;i<w.length;i++)z+=x[i]*w[i]
      const step=(Math.max(l,Math.min(h,z))-z)/norm
      for(let i=0;i<w.length;i++)x[i]+=step*w[i]
      return Math.abs(step)*norm
    }
  }
  const constraints=forms.map((f,i)=>slab(f,rows[i].T-rows[i].abs_error_T,
    rows[i].T+rows[i].abs_error_T))
  function project(x){
    for(let j=0;j<x.length;j+=2){
      const p=x[j],u=Math.abs(x[j+1])
      if(u<=p*(1-p))continue
      // Nearest point of the upper parabola by monotone stationarity.
      let l=0,h=1
      for(let i=0;i<42;i++){
        const m=(l+h)/2
        if(m-p+(m*(1-m)-u)*(1-2*m)>0)h=m
        else l=m
      }
      const v=x[j]=(l+h)/2
      x[j+1]=Math.sign(x[j+1])*v*(1-v)
    }
  }
  function replay(x){
    const intervals_nm=[],values=[target,...forms].map(()=>0)
    for(let i=0;i<n;i++){
      const p=x[2*i],u=x[2*i+1]
      if(!(p>0))continue
      const a=axis[i],b=axis[i+1],w=b-a
      const left=Math.max(a,a+w*((1+u/p-p)/2)),right=Math.min(b,a+w*((1+u/p+p)/2))
      if(!(left<right))continue
      intervals_nm.push([left,right])
      const mid=((left-a)+(right-a))/(2*w)
      for(let j=0;j<values.length;j++){
        const [c,d]=(j?forms[j-1]:target)[i]
        values[j]+=(right-left)/w*(c+(d-c)*mid)
      }
    }
    const [target_T,...reading_T]=values
    const error=rows.reduce((v,r,i)=>Math.max(v,Math.abs(r.T-reading_T[i])-r.abs_error_T),0)
    return {intervals_nm,target_T,reading_T,error}
  }
  function search(high){
    let best,lo=bounds[0],hi=bounds[1]
    let seed=Array.from({length:2*n},(_,i)=>i%2?0:.5)
    for(let j=0;j<=18;j++){
      const level=j?(lo+hi)/2:high?lo:hi
      const objective=slab(target,high?level:0,high?1:level)
      const x=seed.slice()
      for(let i=0;i<320;i++){
        let change=objective(x)
        for(const step of constraints)change=Math.max(change,step(x))
        project(x)
        if(change<1e-12)break
      }
      const r=replay(x)
      const pass=r.error<=1e-10&&(high?r.target_T>=level-1e-10:r.target_T<=level+1e-10)
      if(pass){
        seed=x
        if(!best||(high?r.target_T>best.target_T:r.target_T<best.target_T))best=r
      }
      if(!j&&!pass)break
      if(pass===high)lo=level
      else hi=level
    }
    if(!best)return null
    best.gap=high?bounds[1]-best.target_T:best.target_T-bounds[0]
    if(!(best.gap>=-1e-9))throw Error("Unresolved witness and bound")
    return best
  }
  const low=search(false),high=search(true)
  return {status:low&&high?"replayed":"unresolved",low,high}
}
