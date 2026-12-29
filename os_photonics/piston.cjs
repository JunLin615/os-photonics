"use strict"
const label=x=>typeof x==="string"&&x.trim()
const pair=x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)
const sinc=x=>Math.abs(x)<1e-6?1-x*x/6:Math.sin(x)/x
// Negative derivative of sinc, including the small-phase limit.
const odd=x=>Math.abs(x)<.01?x*(1/3-x*x*(1/30-x*x/840)):(sinc(x)-Math.cos(x))/x
module.exports=function piston(input){
  const {source,clock,frame,positive,history_s_nm,interpolation,
    wavelength_nm,window_s,theta_rad,rate_e_s,motion_bound,clock_offset}=input
  if(![source,clock,frame].every(label)||positive!=="away"||
    !pair(window_s)||!(window_s[1]>window_s[0])||
    ![rate_e_s,wavelength_nm].every(v=>Number.isFinite(v)&&v>0)||
    !Number.isFinite(theta_rad)||Math.abs(theta_rad)>1e8||
    !Array.isArray(history_s_nm)||history_s_nm.length<2||history_s_nm.length>65537||
    !history_s_nm.every((row,i)=>pair(row)&&(!i||row[0]>history_s_nm[i-1][0])))
    throw Error("Specify signed samples on one increasing clock, reference plane, phase and exposure")
  const gate=input.gate
  if(gate!==undefined&&(!label(gate?.source)||gate.interpolation!=="linear"||
    !Array.isArray(gate.transmission)||gate.transmission.length!==history_s_nm.length||
    !gate.transmission.every(x=>Number.isFinite(x)&&x>=0&&x<=1)||clock_offset!==undefined))
    throw Error("Require synchronized linear gate transmission at every motion timestamp")
  if(gate?.bounds!==undefined&&(!Array.isArray(gate.bounds)||gate.bounds.length!==history_s_nm.length||
    !gate.bounds.every((p,i)=>pair(p)&&p[0]>=0&&p[0]<=gate.transmission[i]&&
      p[1]>=gate.transmission[i]&&p[1]<=1)))throw Error("Gate bounds must contain nominal transmissions in [0,1]")
  const [start,end]=window_s,duration=end-start,total=duration*rate_e_s
  if(!Number.isFinite(total)||!total)throw Error("Unresolved exposure scale")
  const fail=reason=>({status:"unresolved",reason})
  if(start<history_s_nm[0][0]||end>history_s_nm.at(-1)[0])return fail("coverage")
  const bounded=interpolation==="bounded_acceleration"
  if(bounded&&motion_bound===undefined)return fail("motion_between_samples")
  if(motion_bound!==undefined&&(!bounded||!label(motion_bound?.source)||
    ![motion_bound.acceleration_nm_s2,motion_bound.sample_error_nm].every(x=>Number.isFinite(x)&&x>=0)||
    Object.keys(motion_bound).some(key=>!["source","acceleration_nm_s2","sample_error_nm"].includes(key))))
    throw Error("Provide a sourced acceleration and sample error bound")
  let radius=0
  if(!bounded&&interpolation!=="linear")return fail("motion_between_samples")
  const k=4*Math.PI/wavelength_nm
  let re=0,im=0,mean=0,m2=0,mass=0,segments=0
  for(let i=1;i<history_s_nm.length;i++){
    const [a,u]=history_s_nm[i-1],[b,v]=history_s_nm[i]
    const l=Math.max(start,a),h=Math.min(end,b)
    if(l>=h)continue
    const z=t=>u+(v-u)*((t-a)/(b-a))
    const left=z(l),right=z(h),mid=(left+right)/2,half=(right-left)/2
    if(!Number.isFinite(b-a)||!(Math.max(Math.abs(u*k),Math.abs(v*k))<=1e8))
      return fail("phase_precision")
    const g=t=>gate===undefined?1:
      gate.transmission[i-1]*((b-t)/(b-a))+gate.transmission[i]*((t-a)/(b-a))
    const gl=g(l),gh=g(h),gm=(gl+gh)/2
    if(gm===0)continue
    const skew=(gh-gl)/(2*gm)
    const w=(h-l)/duration*gm,amp=w*sinc(k*half),quad=w*skew*odd(k*half)
    if(bounded){
      // Linear remainder at each time is bounded by A(t-a)(b-t)/2.
      // Use positive-weight Simpson on the actual clipped interval.
      const x=l-a,y=b-h,d=h-l
      const average=((1-skew)*x*(y+d)+4*(x+d/2)*(y+d/2)+(1+skew)*(x+d)*y)/6
      const deviation=motion_bound.sample_error_nm+motion_bound.acceleration_nm_s2*average/2
      radius+=w*Math.min(2,k*deviation)
    }
    re+=amp*Math.cos(k*mid)-quad*Math.sin(k*mid)
    im+=amp*Math.sin(k*mid)+quad*Math.cos(k*mid)
    // Combine centered moments to retain small motion under a large piston.
    if(!w)return fail("time_precision")
    const delta=(mid-mean)+half*skew/3
    m2+=w*(half**2*(1/3-skew**2/9)+delta**2*mass/(mass+w))
    mean+=delta*w/(mass+w)
    mass+=w
    segments++
  }
  if(gate&&!(mass*total>0))return fail("no_exposure")
  const counts=gate?mass*total:total
  if((!gate&&Math.abs(mass-1)>1e-10)||![re,im,m2,mean].every(Number.isFinite))return fail("precision")
  re/=mass;im/=mass
  const signal=re*Math.cos(theta_rad)-im*Math.sin(theta_rad)
  const p=Math.max(0,Math.min(1,(1+signal)/2))
  const nominal={status:"integrated",segments,...(gate?{effective_s:mass*duration,total_e:counts}:{}),mean_nm:mean,std_nm:Math.sqrt(m2/mass),
    rms_nm:Math.hypot(mean,Math.sqrt(m2/mass)),coherence:[re,im],
    fractions:[p,1-p],expected_e:[counts*p,counts*(1-p)]}
  if(gate?.bounds!==undefined)return calibrate(input,nominal,fail)
  if(clock_offset!==undefined)return timing(input,nominal,k,total,fail)
  if(!bounded)return nominal
  if(!Number.isFinite(radius))return fail("precision")
  radius=Math.min(2,radius/mass)
  const bounds=x=>[Math.max(0,x-radius/2),Math.min(1,x+radius/2)]
  const fractions=nominal.fractions.map(bounds)
  return {status:"outer_only",nominal,coherence_radius:radius,fractions,
    expected_e:fractions.map(pair=>pair.map(v=>counts*v))}
}

// A shared additive shutter-clock offset preserves exposure length.
// Between endpoint crossings the derivative of the integrated cosine
// is the trailing cosine minus the leading cosine. Both phases are affine.
function timing(input,nominal,k,total,fail){
  const {clock_offset,history_s_nm:rows,window_s:[a,b],theta_rad:theta,motion_bound}=input
  if(!label(clock_offset?.source)||!pair(clock_offset.range_s)||
      Object.keys(clock_offset).some(key=>!["source","range_s"].includes(key)))
    throw Error("Specify clock_offset source and range_s")
  const [lo,hi]=clock_offset.range_s
  if(lo>0||hi<0)throw Error("Include zero in the clock offset range")
  if(a+lo<rows[0][0]||b+hi>rows.at(-1)[0])return fail("clock_coverage")
  const offsets=new Set([lo,0,hi])
  let radius=0
  for(let j=0;j<rows.length;j++){
    const [time,z]=rows[j]
    for(const edge of [a,b]){
      const t=time-edge
      if(t>lo&&t<hi)offsets.add(t)
    }
    if(j&&time>a+lo&&rows[j-1][0]<b+hi){
      if(Math.max(Math.abs(z*k),Math.abs(rows[j-1][1]*k))>1e8)return fail("phase_precision")
      if(motion_bound){
        const {sample_error_nm:e,acceleration_nm_s2:A}=motion_bound
        radius=Math.max(radius,Math.min(2,k*(e+A*((time-rows[j-1][0])/2)**2/2)))
      }
    }
  }
  function phase(t){
    let i=0,j=rows.length-1
    while(i+1<j){
      const m=(i+j)>>1
      if(rows[m][0]<t)i=m
      else j=m
    }
    const [x,u]=rows[i],[y,v]=rows[j]
    return theta+k*(u+(v-u)*((t-x)/(y-x)))
  }
  const cuts=[...offsets].sort((x,y)=>x-y)
  const limit=Math.floor(4e6/rows.length)
  if(cuts.length>limit)return fail("clock_budget")
  for(let i=1;i<cuts.length;i++){
    const l=cuts[i-1],h=cuts[i]
    for(const sign of [-1,1]){
      const x=(phase(b+l)+sign*phase(a+l))/(2*Math.PI)
      const y=(phase(b+h)+sign*phase(a+h))/(2*Math.PI)
      if(!Number.isFinite(x+y))return fail("phase_precision")
      if(x===y)continue
      const first=Math.ceil(Math.min(x,y)),last=Math.floor(Math.max(x,y))
      if(last-first>limit)return fail("clock_budget")
      for(let m=first;m<=last;m++){
        const t=l+(h-l)*((m-x)/(y-x))
        if(l<t&&t<h)offsets.add(t)
        if(offsets.size>limit)return fail("clock_budget")
      }
    }
  }
  let lower=Infinity,upper=-Infinity
  const extrema_s=[]
  for(const t of offsets){
    if(Math.abs(((b+t)-(a+t))/(b-a)-1)>1e-10)return fail("time_precision")
    const out=t===0?nominal:module.exports({...input,clock_offset:undefined,window_s:[a+t,b+t],
      interpolation:"linear",motion_bound:undefined})
    if(out.status!=="integrated")return fail(out.reason)
    const value=out.fractions[0]
    if(value<lower){lower=value;extrema_s[0]=t}
    if(value>upper){upper=value;extrema_s[1]=t}
  }
  const x=Math.max(0,lower-radius/2),y=Math.min(1,upper+radius/2)
  const fractions=[[x,y],[1-y,1-x]]
  return {status:"outer_only",nominal,clock_offset,extrema_s,linear_fraction:[lower,upper],
    motion_radius:radius,evaluations:offsets.size,fractions,
    expected_e:fractions.map(row=>row.map(v=>v*total))}
}

// Basis contributions are shared by the two adjacent segments at each
// knot. For a normalized scalar observation choose the upper weight
// exactly where its value exceeds the candidate mean (reverse for min).
function weighted(rows,index,sign){
  const ordered=rows.slice().sort((a,b)=>sign*(b.values[index]-a.values[index]))
  let num=0,den=0
  for(const r of ordered){
    num+=r.low*r.values[index]
    den+=r.low
  }
  let best=num/den
  for(const r of ordered){
    const delta=r.high-r.low
    num+=delta*r.values[index]
    den+=delta
    if(sign*(num/den-best)>0)best=num/den
  }
  return best
}

function calibrate(input,nominal,fail){
  const {gate,history_s_nm:history,window_s:[a,b],theta_rad,rate_e_s}=input
  const rows=history.map(()=>({mass:0,x:0,y:0,error:0}))
  for(let i=1;i<history.length;i++){
    const pair=history.slice(i-1,i+1)
    const l=Math.max(pair[0][0],a),h=Math.min(pair[1][0],b)
    if(l>=h)continue
    for(let j=0;j<2;j++){
      const out=module.exports({...input,history_s_nm:pair,window_s:[l,h],rate_e_s:1,
        gate:{source:gate.source,interpolation:"linear",transmission:[1-j,j]}})
      if(out.status==="unresolved")return fail(out.reason)
      const {effective_s:t,coherence:[x,y]}=out.nominal??out
      const r=rows[i-1+j]
      r.mass+=t;r.x+=t*x;r.y+=t*y;r.error+=t*(out.coherence_radius??0)
    }
  }
  const expected_e=[[0,0],[0,0]],total_e=[0,0],active=[]
  rows.forEach(({mass,x,y,error},i)=>{
    if(!mass)return
    const low=mass*gate.bounds[i][0],high=mass*gate.bounds[i][1]
    x/=mass;y/=mass;error=error/mass+1e-12
    const v=x*Math.cos(theta_rad)-y*Math.sin(theta_rad)
    const values=[x,y,v].flatMap(z=>[Math.max(-1,z-error),Math.min(1,z+error)])
    active.push({low,high,values})
    total_e[0]+=low*rate_e_s
    total_e[1]+=high*rate_e_s
    for(let j=0;j<2;j++){
      expected_e[j][0]+=low*rate_e_s*(1+(j?-values[5]:values[4]))/2
      expected_e[j][1]+=high*rate_e_s*(1+(j?-values[4]:values[5]))/2
    }
  })
  if(!(total_e[0]>0))return fail("possible_dark_gate")
  const [x,y,[lo,hi]]=[0,2,4].map(i=>[weighted(active,i,-1),weighted(active,i+1,1)])
  const radius=Math.hypot(...[x,y].map((p,j)=>Math.max(...p.map(v=>Math.abs(v-nominal.coherence[j])))))
  const fractions=[[(1+lo)/2,(1+hi)/2],[(1-hi)/2,(1-lo)/2]]
  return {status:"outer_only",nominal,coherence_box:[x,y],coherence_radius:radius,
    total_e,expected_e,fractions}
}
