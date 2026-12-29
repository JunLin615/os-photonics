"use strict"
const film=require("./film.cjs")
const sampled=require("./thermalindex.cjs")
const positive=x=>Number.isFinite(x)&&x>0
function check(ok,m){if(!ok)throw Error(m)}
module.exports=function thermalloop({source,stack,reference_K:ref,valid_K:range,bath_K:b,
  conductance_W_K:g,capacity_J_K:c,power_W:p,intervals:n=128,margin_W_K:tol,hold,lines}){
  check(typeof source==="string"&&source.trim()&&[ref,b,g,c].every(positive)&&
    Number.isFinite(p)&&p>=0&&positive(tol)&&Array.isArray(range)&&range.length===2&&
    range.every(positive)&&range[0]<range[1]&&range[0]<=ref&&ref<=range[1]&&
    Number.isInteger(n)&&n>=4&&n<=4096&&Array.isArray(stack.layers)&&
    stack.layers.length&&stack.layers.length*n<=100000&&
    Object.keys(stack).every(k=>["incident_n","substrate_n","wavelength_nm","polarization","angle_deg","layers"].includes(k)),
    "Require a film, thermal range, slope margin and scan budget")
  const [lo,hi]=range,cache=new Map()
  if(lines!==undefined){
    check(stack.wavelength_nm===undefined&&Array.isArray(lines)&&lines.length&&lines.length<=32&&
      lines.every((r,j)=>Array.isArray(r)&&r.length===2&&r.every(positive)&&
        (!j||r[0]>lines[j-1][0]))&&Math.abs(lines.reduce((s,r)=>s+r[1],0)-1)<1e-12,
      "Specify ordered [vacuum nm, power fraction] lines instead of stack.wavelength_nm")
  }
  const spectrum=lines??[[stack.wavelength_nm,1]]
  const work=stack.layers.length*spectrum.length
  check(work*n<=100000,"Reduce spectral scan budget")
  function optical(t,wavelength_nm){
    const d=t-ref
    const layers=stack.layers.map(l=>{
      if(l.thermal_index!==undefined){
        check(l.n===undefined&&l.dn_dK===undefined&&l.dk_dK===undefined&&positive(l.thickness_nm)&&
          Number.isFinite(l.expansion_per_K)&&1+d*l.expansion_per_K>0,"Conflicting thermal layer laws")
        return {n:sampled(l.thermal_index,wavelength_nm,t).n,
          thickness_nm:l.thickness_nm*(1+d*l.expansion_per_K)}
      }
      check(Array.isArray(l.n)&&l.n.length===2&&[...l.n,l.dn_dK,l.dk_dK,l.expansion_per_K].every(Number.isFinite)
        &&positive(l.thickness_nm),"Specify [n,k] and thermal coefficients")
      return {n:[l.n[0]+d*l.dn_dK,l.n[1]+d*l.dk_dK],thickness_nm:l.thickness_nm*(1+d*l.expansion_per_K)}
    })
    const {A,R,T,balance_error}=film({...stack,wavelength_nm,layers})
    check(A>=-1e-10&&A<=1+1e-10&&Math.abs(balance_error)<1e-9,"Unresolved absorption")
    return {A,R,T}
  }
  function evaluate(t){
    if(cache.has(t))return cache.get(t)
    let A=0,R=0,T=0
    const resolved=[]
    for(const [w,f] of spectrum){
      const r=optical(t,w)
      A+=f*r.A;R+=f*r.R;T+=f*r.T
      if(lines)resolved.push({...r,wavelength_nm:w,absorbed_W:p*f*r.A})
    }
    const net_W=p*A-g*(t-b)
    check(Number.isFinite(net_W),"Unresolved thermal balance")
    const row={temperature_K:t,A,R,T,net_W,...(lines?{lines:resolved}:{})}
    cache.set(t,row)
    return row
  }
  check((hi-lo)/(2*n)>8*Number.EPSILON*hi,"Temperature grid below precision")
  const scan=Array.from({length:2*n+1},(_,i)=>evaluate(i===2*n?hi:lo+(hi-lo)*i/(2*n)))
  // A cusp can touch zero without either uniform scan crossing it.
  const knots=[...new Set(stack.layers.flatMap(l=>l.thermal_index?.planes.map(p=>p.temperature_K)??[])
    .filter(t=>t>lo&&t<hi))].sort((a,b)=>a-b)
  check(knots.length<=1024&&knots.length*work<=100000,"Reduce thermal knots")
  const knotRows=knots.map(evaluate)
  function roots(stride){
    const grid=[...new Set([...scan.filter((_,i)=>i%stride===0),...knotRows])]
      .sort((a,b)=>a.temperature_K-b.temperature_K)
    const zero=r=>r.net_W===0
    const out=[]
    for(let i=0;i<grid.length;i++){
      if(i&&!zero(grid[i-1])&&!zero(grid[i])&&Math.sign(grid[i-1].net_W)*Math.sign(grid[i].net_W)<0){
        let l=grid[i-1],r=grid[i]
        for(let j=0;j<56;j++){
          const mid=evaluate(l.temperature_K+(r.temperature_K-l.temperature_K)/2)
          if(mid===l||mid===r)break
          if(mid.net_W===0){l=r=mid;break}
          if(Math.sign(mid.net_W)===Math.sign(l.net_W))l=mid
          else r=mid
        }
        out.push(Math.abs(l.net_W)<Math.abs(r.net_W)?l:r)
      }
      if(zero(grid[i]))out.push(grid[i])
    }
    return out
  }
  const coarse=roots(2),fine=roots(1)
  // A temperature-parametrized power curve remains regular at folds.
  // Keep the original fixed-power scan independent of these candidates.
  function required(row){
    const power=g*(row.temperature_K-b)/row.A
    return row.A>1e-10&&power>=0&&Number.isFinite(power)?power:null
  }
  function turns(stride){
    const out=[]
    for(let i=stride;i+stride<scan.length;i+=stride){
      const left=scan[i-stride],right=scan[i+stride]
      const [u,v,w]=[left,scan[i],right].map(required)
      if([u,v,w].includes(null))continue
      const sign=v<u&&v<=w?1:v>u&&v>=w?-1:0
      if(!sign)continue
      let a=left.temperature_K,bound=right.temperature_K,best=scan[i]
      for(let j=0;j<52;j++){
        const d=(bound-a)/3
        const l=evaluate(a+d),r=evaluate(bound-d)
        if(required(l)===null||required(r)===null){best=null;break}
        for(const row of [l,r])if(sign*(required(row)-required(best))<0)best=row
        if(sign*(required(l)-required(r))<0)bound=r.temperature_K
        else a=l.temperature_K
      }
      if(best)out.push({kind:sign===1?"minimum":"maximum",temperature_K:best.temperature_K,
        power_W:required(best),bracket_K:[left.temperature_K,right.temperature_K]})
    }
    return out
  }
  const folds=turns(1),coarse_folds=turns(2)
  const near_folds=folds.filter(f=>Math.abs(p-f.power_W)<=1e-10*Math.max(p,f.power_W))
  const missed_pairs=folds.filter(f=>{
    const [a,z]=f.bracket_K
    const sign=f.kind==="minimum"?1:-1
    return !near_folds.includes(f)&&sign*(p-f.power_W)>0&&[a,z].every(t=>sign*(required(evaluate(t))-p)>0)
      &&fine.filter(e=>e.temperature_K>=a&&e.temperature_K<=z).length<2
  })
  const equilibria=fine.map(row=>{
    if(Math.abs(row.net_W)>1e-10*Math.max(p,g*(hi-lo)))return {...row,stability:"residual"}
    const t=row.temperature_K,h=Math.min((hi-lo)/(4*n),t-lo,hi-t,
      ...knots.filter(v=>v!==t).map(v=>Math.abs(v-t)))
    if(!(t-h/2<t&&t+h/2>t))return {...row,stability:"boundary"}
    if(knots.includes(t)){
      const sided=s=>[ (row.net_W-evaluate(t-s).net_W)/s, (evaluate(t+s).net_W-row.net_W)/s ]
      const old=sided(h),slopes=sided(h/2)
      const signs=slopes.map((v,i)=>Math.abs(v)>tol+Math.abs(v-old[i])?Math.sign(v):0)
      const stability=signs.includes(0)?"marginal":signs[0]!==signs[1]?"one_sided":
        signs[0]<0?"stable":"unstable"
      return {...row,stability,side_slopes_W_K:slopes,coarse_side_slopes_W_K:old,linear_time_s:null}
    }
    const slope=s=>(evaluate(t+s).net_W-evaluate(t-s).net_W)/(2*s)
    const a=slope(h),d=slope(h/2),change=Math.abs(a-d)
    check([a,d,change].every(Number.isFinite),"Unresolved slope")
    const stability=Math.abs(d)<=tol+change?"marginal":d<0?"stable":"unstable"
    return {...row,stability,slope_W_K:d,change_W_K:change,
      linear_time_s:stability==="marginal"?null:c/Math.abs(d),fixed_point_gain:1+d/g}
  })
  function transient({initial_K:start,duration_s:duration,steps,atol_K:tolK}){
    check(Number.isFinite(start)&&start>=lo&&start<=hi&&positive(duration)&&
      positive(tolK)&&Number.isInteger(steps)&&steps>=2&&steps<=8192&&
      steps*work<=100000,"Invalid hold or step budget")
    function trace(m){
      const dt=duration/m
      check(positive(dt)&&positive(dt*g/c),"Time step below precision")
      const history=[],factor=s=>-Math.expm1(-s*g/c)
      let t=start,heat=0,removed=0
      function advance(t,s,row){
        const next=t+(p*row.A/g-(t-b))*factor(s)
        check(next>=lo&&next<=hi,"Hold leaves valid_K, reduce step or duration")
        return next
      }
      for(let i=0;i<=m;i++){
        const row=evaluate(t)
        history.push({time_s:i===m?duration:i*dt,...row})
        if(i===m)break
        const mid=evaluate(advance(t,dt/2,row))
        const next=advance(t,dt,mid)
        heat+=p*mid.A*dt
        removed+=g*(mid.temperature_K-b)*dt
        t=next
      }
      const storage=c*(t-start),residual=heat-removed-storage
      check([heat,removed,storage,residual].every(Number.isFinite),"Energy overflow")
      return {history,absorbed_J:heat,bath_J:removed,stored_J:storage,residual_J:residual}
    }
    const coarse=trace(steps),fine=trace(2*steps)
    const change_K=coarse.history.reduce((d,r,i)=>
      Math.max(d,Math.abs(r.temperature_K-fine.history[2*i].temperature_K)),0)
    return {...fine,change_K,coarse_residual_J:coarse.residual_J,
      status:change_K<=tolK&&Math.abs(fine.residual_J)<=tolK*c?"sampled":"unresolved"}
  }
  return {source,...(hold===undefined?{}:{transient:transient(hold)}),scan,knotRows,folds,coarse_folds,near_folds,missed_pairs,equilibria,coarse_K:coarse.map(r=>r.temperature_K),
    status:missed_pairs.length||coarse.length!==fine.length?"grid_sensitive":near_folds.length?"unresolved":!fine.length?"none_detected":
      equilibria.every(e=>["stable","unstable"].includes(e.stability))?"sampled":"unresolved"}
}
