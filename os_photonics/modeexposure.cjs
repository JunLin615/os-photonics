"use strict"
const piston=require("./piston.cjs")
function check(ok,message){if(!ok)throw Error(message)}
// Matched scalar pupil. Each zone represents a prescribed share
// of the common launch and receive intensity, with no lateral transfer.
module.exports=function modeexposure(input){
  const {zones,times_s,theta_rad,rate_e_s,interpolation,gate,window_s}=input
  check(Array.isArray(zones)&&zones.length>=1&&zones.length<=128&&
    Array.isArray(times_s)&&times_s.length>=2&&zones.length**2*times_s.length<=1e6&&
    ["linear","bounded_acceleration"].includes(interpolation)&&gate?.bounds===undefined&&input.clock_offset===undefined&&
    input.motion_bound===undefined&&Number.isFinite(theta_rad)&&Math.abs(theta_rad)<=1e8,
    "Require a synchronized calibrated linear exposure within the zone-pair budget")
  const bounded=interpolation==="bounded_acceleration"
  const common=input.common_bound
  check(bounded||(!common&&zones.every(z=>z.motion_bound===undefined)),"Declare bounded acceleration for motion errors")
  if(bounded&&zones.some(z=>z.motion_bound===undefined))
    return {status:"unresolved",reason:"motion_between_samples"}
  const valid=b=>typeof b?.source==="string"&&b.source.trim()&&
    [b.sample_error_nm,b.acceleration_nm_s2].every(x=>Number.isFinite(x)&&x>=0)
  if(bounded)check(zones.every(z=>valid(z.motion_bound))&&(common===undefined||valid(common)),
    "Provide sourced bounds on residual and common displacement errors")
  const names=new Set()
  for(const z of zones){
    check(typeof z.id==="string"&&z.id.trim()&&!names.has(z.id)&&
      Number.isFinite(z.weight)&&z.weight>0&&Array.isArray(z.z_nm)&&
      z.z_nm.length===times_s.length&&z.z_nm.every(Number.isFinite),
      "Require distinct weighted zones with signed motion at each time")
    names.add(z.id)
  }
  const sum=zones.reduce((s,z)=>s+z.weight,0)
  check(Number.isFinite(sum),"Weight overflow")
  const weights=zones.map(z=>z.weight/sum)
  let x=0,y=0,power=0,total,amplitudeRadius=0,powerRadius=0
  const means=[]
  for(let i=0;i<zones.length;i++){
    const w=weights[i]
    power+=w*w
    for(let j=-1;j<i;j++){
      const history_s_nm=times_s.map((t,k)=>[t,zones[i].z_nm[k]-(j<0?0:zones[j].z_nm[k])])
      let bound
      if(bounded){
        const m=zones[i].motion_bound,other=j<0?common:zones[j].motion_bound
        bound={source:"relative bound",sample_error_nm:m.sample_error_nm+(other?.sample_error_nm??0),
          acceleration_nm_s2:m.acceleration_nm_s2+(other?.acceleration_nm_s2??0)}
      }
      const out=piston({...input,history_s_nm,theta_rad:0,motion_bound:bound})
      if(out.status==="unresolved")return out
      const r=out.nominal??out
      const radius=out.coherence_radius??0
      const [a,b]=r.coherence
      if(j<0){
        total=r.total_e??(window_s[1]-window_s[0])*rate_e_s
        means.push({id:zones[i].id,weight:w,coherence:[a,b]})
        x+=w*a;y+=w*b;amplitudeRadius+=w*radius
      }else{
        power+=2*w*weights[j]*a
        powerRadius+=2*w*weights[j]*radius
      }
    }
  }
  const coherent=x*x+y*y
  if(power>1+1e-10||power<coherent-1e-10)return {status:"unresolved",reason:"moment_closure"}
  power=Math.max(0,Math.min(1,power))
  const cross=x*Math.cos(theta_rad)-y*Math.sin(theta_rad)
  const ports=[1,-1].map(s=>Math.max(0,(1+power+2*s*cross)/4))
  const area=[1,-1].map(s=>Math.max(0,(1+s*cross)/2))
  const nominal={status:"integrated",means,mean_amplitude:[x,y],coupled:power,
    temporal_variance:Math.max(0,power-coherent),fractions:ports,expected_e:ports.map(f=>total*f),
    rejected_e:total*(1-power)/2,area_expected_e:area.map(f=>total*f)}
  if(!bounded)return nominal
  const interval=(v,e)=>[Math.min(1,Math.max(0,v-e)),Math.min(1,v+e)]
  const [lo,hi]=interval(Math.sqrt(coherent),amplitudeRadius)
  const coupled=interval(power,powerRadius)
  coupled[0]=Math.min(coupled[1],Math.max(coupled[0],lo*lo))
  const fractions=ports.map(p=>interval(p,(powerRadius+2*amplitudeRadius)/4))
  return {status:"outer_only",nominal,amplitude_radius:amplitudeRadius,coupled,
    temporal_variance:[Math.max(0,coupled[0]-hi*hi),Math.max(0,coupled[1]-lo*lo)],
    fractions,expected_e:fractions.map(row=>row.map(v=>total*v)),
    rejected_e:[total*(1-coupled[1])/2,total*(1-coupled[0])/2],
    area_expected_e:area.map(p=>interval(p,amplitudeRadius/2).map(v=>total*v))}
}
