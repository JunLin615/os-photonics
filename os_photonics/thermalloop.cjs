"use strict"
const film=require("./film.cjs")
const positive=x=>Number.isFinite(x)&&x>0
function check(ok,m){if(!ok)throw Error(m)}
module.exports=function thermalloop({source,stack,reference_K:ref,valid_K:range,bath_K:b,
  conductance_W_K:g,capacity_J_K:c,power_W:p,intervals:n=128,margin_W_K:tol}){
  check(typeof source==="string"&&source.trim()&&[ref,b,g,c].every(positive)&&
    Number.isFinite(p)&&p>=0&&positive(tol)&&Array.isArray(range)&&range.length===2&&
    range.every(positive)&&range[0]<range[1]&&range[0]<=ref&&ref<=range[1]&&
    Number.isInteger(n)&&n>=4&&n<=4096&&Array.isArray(stack.layers)&&
    stack.layers.length&&stack.layers.length*n<=100000&&
    Object.keys(stack).every(k=>["incident_n","substrate_n","wavelength_nm","polarization","angle_deg","layers"].includes(k)),
    "Require a film, thermal range, slope margin and scan budget")
  const [lo,hi]=range,cache=new Map()
  function evaluate(t){
    if(cache.has(t))return cache.get(t)
    const d=t-ref
    const layers=stack.layers.map(l=>{
      check(Array.isArray(l.n)&&l.n.length===2&&[...l.n,l.dn_dK,l.dk_dK,l.expansion_per_K].every(Number.isFinite)
        &&positive(l.thickness_nm),"Specify [n,k] and thermal coefficients")
      return {n:[l.n[0]+d*l.dn_dK,l.n[1]+d*l.dk_dK],thickness_nm:l.thickness_nm*(1+d*l.expansion_per_K)}
    })
    const {A,R,T,balance_error}=film({...stack,layers})
    check(A>=-1e-10&&A<=1+1e-10&&Math.abs(balance_error)<1e-9,"Unresolved absorption")
    const net_W=p*A-g*(t-b)
    check(Number.isFinite(net_W),"Unresolved thermal balance")
    const row={temperature_K:t,A,R,T,net_W}
    cache.set(t,row)
    return row
  }
  check((hi-lo)/(2*n)>8*Number.EPSILON*hi,"Temperature grid below precision")
  const scan=Array.from({length:2*n+1},(_,i)=>evaluate(i===2*n?hi:lo+(hi-lo)*i/(2*n)))
  function roots(stride){
    const out=[]
    for(let i=0;i<scan.length;i+=stride){
      if(i&&Math.sign(scan[i-stride].net_W)*Math.sign(scan[i].net_W)<0){
        let l=scan[i-stride],r=scan[i]
        for(let j=0;j<56;j++){
          const mid=evaluate(l.temperature_K+(r.temperature_K-l.temperature_K)/2)
          if(mid===l||mid===r)break
          if(mid.net_W===0){l=r=mid;break}
          if(Math.sign(mid.net_W)===Math.sign(l.net_W))l=mid
          else r=mid
        }
        out.push(Math.abs(l.net_W)<Math.abs(r.net_W)?l:r)
      }
      if(scan[i].net_W===0)out.push(scan[i])
    }
    return out
  }
  const coarse=roots(2),fine=roots(1)
  const equilibria=fine.map(row=>{
    if(Math.abs(row.net_W)>1e-10*Math.max(p,g*(hi-lo)))return {...row,stability:"residual"}
    const t=row.temperature_K,h=Math.min((hi-lo)/(4*n),t-lo,hi-t)
    if(!(t-h/2<t&&t+h/2>t))return {...row,stability:"boundary"}
    const slope=s=>(evaluate(t+s).net_W-evaluate(t-s).net_W)/(2*s)
    const a=slope(h),d=slope(h/2),change=Math.abs(a-d)
    check([a,d,change].every(Number.isFinite),"Unresolved slope")
    const stability=Math.abs(d)<=tol+change?"marginal":d<0?"stable":"unstable"
    return {...row,stability,slope_W_K:d,change_W_K:change,
      linear_time_s:stability==="marginal"?null:c/Math.abs(d),fixed_point_gain:1+d/g}
  })
  return {source,scan,equilibria,coarse_K:coarse.map(r=>r.temperature_K),
    status:coarse.length!==fine.length?"grid_sensitive":!fine.length?"none_detected":
      equilibria.every(e=>["stable","unstable"].includes(e.stability))?"sampled":"unresolved"}
}
