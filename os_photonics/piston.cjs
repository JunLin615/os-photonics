"use strict"
const label=x=>typeof x==="string"&&x.trim()
const pair=x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)
const sinc=x=>Math.abs(x)<1e-6?1-x*x/6:Math.sin(x)/x
module.exports=function piston({source,clock,frame,positive,history_s_nm,interpolation,
    wavelength_nm,window_s,theta_rad,rate_e_s,motion_bound}){
  if(![source,clock,frame].every(label)||positive!=="away"||
    !pair(window_s)||!(window_s[1]>window_s[0])||
    ![rate_e_s,wavelength_nm].every(v=>Number.isFinite(v)&&v>0)||
    !Number.isFinite(theta_rad)||Math.abs(theta_rad)>1e8||
    !Array.isArray(history_s_nm)||history_s_nm.length<2||history_s_nm.length>65537||
    !history_s_nm.every((row,i)=>pair(row)&&(!i||row[0]>history_s_nm[i-1][0])))
    throw Error("Specify signed samples on one increasing clock, reference plane, phase and exposure")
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
    const w=(h-l)/duration,amp=w*sinc(k*half)
    if(bounded){
      // Linear remainder at each time is bounded by A(t-a)(b-t)/2.
      // Use positive-weight Simpson on the actual clipped interval.
      const x=l-a,y=b-h,d=h-l
      const average=(x*(y+d)+4*(x+d/2)*(y+d/2)+(x+d)*y)/6
      const deviation=motion_bound.sample_error_nm+motion_bound.acceleration_nm_s2*average/2
      radius+=w*Math.min(2,k*deviation)
    }
    re+=amp*Math.cos(k*mid)
    im+=amp*Math.sin(k*mid)
    // Combine centered moments to retain small motion under a large piston.
    if(!w)return fail("time_precision")
    const delta=mid-mean
    m2+=w*(half**2/3+delta**2*mass/(mass+w))
    mean+=delta*w/(mass+w)
    mass+=w
    segments++
  }
  if(Math.abs(mass-1)>1e-10||![re,im,m2,mean].every(Number.isFinite))return fail("precision")
  re/=mass;im/=mass
  const signal=re*Math.cos(theta_rad)-im*Math.sin(theta_rad)
  const p=Math.max(0,Math.min(1,(1+signal)/2))
  const nominal={status:"integrated",segments,mean_nm:mean,std_nm:Math.sqrt(m2/mass),
    rms_nm:Math.hypot(mean,Math.sqrt(m2/mass)),coherence:[re,im],
    fractions:[p,1-p],expected_e:[total*p,total*(1-p)]}
  if(!bounded)return nominal
  if(!Number.isFinite(radius))return fail("precision")
  radius=Math.min(2,radius/mass)
  const bounds=x=>[Math.max(0,x-radius/2),Math.min(1,x+radius/2)]
  const fractions=nominal.fractions.map(bounds)
  return {status:"outer_only",nominal,coherence_radius:radius,fractions,
    expected_e:fractions.map(pair=>pair.map(v=>total*v))}
}
