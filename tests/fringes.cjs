"use strict"
const solve=require("../os_photonics/fringes.cjs")
const q=require("../os_photonics/examples.cjs").fringes
const check=x=>{if(!x)throw Error("fringe assignment")}
const fit=solve(q)
check(fit.status==="outer_only"&&fit.regions_nm.length===1)
// The first line straddles a phase cut. The true common repeat
// of 300 nm and 320 nm is 4800 nm.
const wide=solve({...q,range_nm:[-5000,6000]})
check(wide.regions_nm.length===3)
wide.regions_nm.forEach(([a,b],i)=>{
  const z=450+4800*(i-1)
  check(a<=z&&z<=b&&b-a<.32)
})
check(solve({...q,range_nm:[450,450]}).regions_nm.length===1)
check(solve({...q,range_nm:[451,500]}).status==="excluded")
check(solve({...q,stationary:false}).status==="unresolved")
const [red,other]=q.channels
const unknown=solve({...q,channels:[red,{...other,zero_error_rad:Math.PI}]})
check(unknown.status==="partial"&&unknown.regions_nm.length===6)
const missing={...red,frames:red.frames.map(f=>({...f,saturated:true}))}
check(solve({...q,channels:[missing]}).status==="unresolved")
// Direct complementary outputs from the reflection path (opposite
// reference phase sign to phasefit). Include a known phase bias.
const expose=require("../os_photonics/piston.cjs")
for(const z of [-1000,-499.9,0,159.8,450,999.9]){
  const channels=q.channels.map(c=>({...c,zero_rad:-.3,frames:c.frames.map(f=>{
    const p=expose({...require("../os_photonics/examples.cjs").piston,
      history_s_nm:[[0,z],[1,z]],wavelength_nm:c.wavelength_nm,theta_rad:-.3-f.phase_rad})
    return {...f,balanced_W:2e-9*(p.fractions[0]-p.fractions[1])}
  })}))
  check(solve({...q,channels}).regions_nm.some(([a,b])=>a<=z&&z<=b))
}

// A repeated motion with negative mean phasor mimics a λ/4 shift.
// Use the continuous sinusoid integral and the error of interpolation.
const A=600/Math.sqrt(24),n=128
const motion={source:"synthetic",repeated:true,frame:q.frame,positive:"away",clock:"trigger",
  window_s:[0,1],history_s_nm:Array.from({length:n+1},(_,i)=>[i/n,A*Math.sin(2*Math.PI*i/n)]),
  interpolation:"bounded_acceleration",motion_bound:{source:"analytic",
    acceleration_nm_s2:A*(2*Math.PI)**2,sample_error_nm:0}}
const line={...red,frames:red.frames.map(f=>({...f,error_W:1e-13,
  balanced_W:-.0802061*2e-9*Math.cos(4*Math.PI*30/600-f.phase_rad)}))}
const trial=c=>solve({...q,range_nm:[-140,140],channels:[c]})
const covers=(r,z)=>r.regions_nm.some(([a,b])=>a<=z&&z<=b)
check(covers(trial(line),-120)&&!covers(trial(line),30))
const fixed=trial({...line,motion})
check(covers(fixed,30)&&!covers(fixed,-120))
motion.motion_bound.sample_error_nm=5
check(trial({...line,motion}).status==="unresolved")
motion.interpolation="linear"
delete motion.motion_bound
motion.history_s_nm=[[0,-150],[1,150]]
check(trial({...line,motion}).reports[0].reason==="motion_phase_unresolved")
motion.window_s=[0,1.1]
check(trial({...line,motion}).reports[0].reason==="coverage")

// A velocity v and a common clock shift delta add v*delta to the
// baseline at both wavelengths. A second color cannot remove this.
const ramp={...motion,history_s_nm:[[0,-30],[1,30]],window_s:[.375,.625]}
const synth=q.channels.map(c=>{
  const k=4*Math.PI/c.wavelength_nm
  const contrast=Math.sin(k*7.5)/(k*7.5)
  return {...c,motion:ramp,frames:c.frames.map(f=>({...f,
    balanced_W:2e-9*contrast*Math.cos(k*45-f.phase_rad)}))}
})
const recover=channels=>solve({...q,range_nm:[-100,100],channels})
const naive=recover(synth)
check(covers(naive,45)&&!covers(naive,30))
const timed=radius=>recover(synth.map(c=>({...c,motion:{...ramp,
  clock_offset:{source:"synthetic clock",range_s:[-radius,radius]}}})))
const uncertain=timed(.25)
for(let i=0;i<=30;i++)check(covers(uncertain,30+i))
check(!covers(uncertain,65)&&timed(.4).status==="unresolved")

const shared_clock={source:"synthetic",clock:ramp.clock,range_s:[-.25,.25]}
const shared=channels=>solve({...q,channels,shared_clock,range_nm:[-100,100]})
const parallel=shared(synth)
check(covers(parallel,30)&&covers(parallel,60))
const reverse={...synth[1],motion:{...ramp,history_s_nm:[[0,30],[1,-30]]}}
const k=4*Math.PI/reverse.wavelength_nm
reverse.frames=other.frames.map(f=>({...f,
  balanced_W:2e-9*Math.sin(k*7.5)/(k*7.5)*Math.cos(k*15-f.phase_rad)}))
const separated=shared([synth[0],reverse])
check(covers(separated,30)&&!covers(separated,45)&&separated.offsets_s[0][0]>.24)
check(shared([reverse,synth[0]]).offsets_s[0][1]===.25)

const errors=(velocity_nm_s,position_nm)=>[synth[0],reverse].map(c=>({...c,
  motion:{...c.motion,ramp_error:{source:"synthetic",pivot_s:.5,velocity_nm_s,position_nm}}}))
const loose=shared(errors(4,2))
check(covers(loose,27)&&covers(loose,33)&&loose.offsets_s[0][0]<.21)
check(shared(errors(1300,0)).status==="unresolved")
check(shared(errors(1150,0)).status==="partial")

// Construct the readings with perturbed speed and pivot position,
// separately from the strip inequalities. Both sides of the pivot.
for(const offset of [-.25,-.11,0,.13,.25]){
  const rows=errors(4,2).map((c,i)=>{
    const speed=i?-64:64,pos=i?2:-2
    const k=4*Math.PI/c.wavelength_nm,a=k*speed*.125
    return {...c,frames:c.frames.map(f=>({...f,balanced_W:2e-9*Math.sin(a)/a*
      Math.cos(k*(30+pos+speed*offset)-f.phase_rad)}))}
  })
  const out=shared(rows)
  check(covers(out,30)&&out.offsets_s.some(([l,h])=>l<=offset&&offset<=h))
}
// Known piston trajectories generate different complex rows even
// at a single command phase. One null frame measures the offset.
{
  const t={"task":"fringes","source":"synthetic stable mirror","frame":"vacuum, normal incidence, fixed reference plane","positive":"away","range_nm":[-20,140],"stationary":true,"channels":[{"id":"line0","wavelength_nm":600,"zero_rad":0,"zero_error_rad":0.002,"calibration":"synthetic stationary reference","cross_limit_W":1e-9,"frames":[{"phase_rad":0,"phase_error_rad":0,"balanced_W":1.394427190999916e-9,"error_W":2e-12,"saturated":false,"motion":{"source":"synthetic triangle","clock":"trigger s","frame":"vacuum, normal incidence, fixed reference plane","positive":"away","history_s_nm":[[0,0],[1,0]],"window_s":[0,1],"interpolation":"linear"}},{"phase_rad":0,"phase_error_rad":0,"balanced_W":-4.98713141624729e-10,"error_W":2e-12,"saturated":false,"motion":{"source":"synthetic triangle","clock":"trigger s","frame":"vacuum, normal incidence, fixed reference plane","positive":"away","history_s_nm":[[0,0],[1,150]],"window_s":[0,1],"interpolation":"linear"}},{"phase_rad":0,"phase_error_rad":0,"balanced_W":1e-10,"error_W":2e-12,"saturated":false,"motion":{"source":"synthetic triangle","clock":"trigger s","frame":"vacuum, normal incidence, fixed reference plane","positive":"away","history_s_nm":[[0,0],[1,300]],"window_s":[0,1],"interpolation":"linear"}},{"phase_rad":0,"phase_error_rad":0,"balanced_W":1.040456403667957e-9,"error_W":2e-12,"saturated":false,"motion":{"source":"synthetic triangle","clock":"trigger s","frame":"vacuum, normal incidence, fixed reference plane","positive":"away","history_s_nm":[[0,-75],[1,-75]],"window_s":[0,1],"interpolation":"linear"}}]}]}
  const r=solve(t)
  check(r.regions_nm.length===1&&r.regions_nm[0][0]>29.8&&r.regions_nm[0][1]<30.2)
  const line=t.channels[0]
  check(Math.hypot(...r.reports[0].steps[2].phasor)<1e-10)
  const noSteps={...line,frames:line.frames.map(({motion,...f})=>f)}
  check(solve({...t,channels:[noSteps]}).status==="unresolved")
  line.frames[1].motion.window_s=[0,2]
  check(solve(t).reports[0].reason==="coverage")
}

{
 const t={"task":"fringes","source":"synthetic stable mirror","frame":"vacuum, normal incidence, fixed reference plane","positive":"away","range_nm":[-1000,1000],"stationary":true,"channels":[{"id":"line0","wavelength_nm":600,"zero_rad":0,"zero_error_rad":0.002,"calibration":"synthetic stationary reference","cross_limit_W":8.276857738120536e-17,"frames":[{"phase_rad":0,"phase_error_rad":0,"seconds":1,"saturated":false,"plus_e":35,"minus_e":270},{"phase_rad":1.5707963267948966,"phase_error_rad":0,"seconds":1,"saturated":false,"plus_e":175,"minus_e":150},{"phase_rad":3.141592653589793,"phase_error_rad":0,"seconds":1,"saturated":false,"plus_e":315,"minus_e":30},{"phase_rad":4.71238898038469,"phase_error_rad":0,"seconds":1,"saturated":false,"plus_e":175,"minus_e":150}],"counting":{"wavelength_nm":600,"qe":[0.7,0.6],"alpha":0.025,"model":"poisson","source":"synthetic"}},{"id":"line1","wavelength_nm":640,"zero_rad":0,"zero_error_rad":0.002,"calibration":"synthetic stationary reference","cross_limit_W":7.759554129488003e-17,"frames":[{"phase_rad":0,"phase_error_rad":0,"seconds":1,"saturated":false,"plus_e":59,"minus_e":250},{"phase_rad":1.5707963267948966,"phase_error_rad":0,"seconds":1,"saturated":false,"plus_e":253,"minus_e":83},{"phase_rad":3.141592653589793,"phase_error_rad":0,"seconds":1,"saturated":false,"plus_e":291,"minus_e":50},{"phase_rad":4.71238898038469,"phase_error_rad":0,"seconds":1,"saturated":false,"plus_e":97,"minus_e":217}],"counting":{"wavelength_nm":640,"qe":[0.7,0.6],"alpha":0.025,"model":"poisson","source":"synthetic"}}]}
 const out=solve(t)
 check(out.counting_union_alpha===.05&&out.regions_nm.length===4)
 check(out.regions_nm.some(([a,b])=>a<=450&&b>=450))
 const [first,second]=t.channels
 const altered=c=>({...t,channels:[c,second]})
 const counts=first.counting
 for(const change of [{wavelength_nm:601},{alpha:.98}]){
   let threw=false
   try{solve(altered({...first,counting:{...counts,...change}}))}catch{threw=true}
   check(threw)
 }
 const lost=solve(altered({...first,frames:first.frames.map(f=>({...f,saturated:true}))}))
 check(lost.counting_union_alpha===.05&&lost.status==="partial")
}

{
  const ids=q.channels.map(c=>c.id)
  const group=ids=>({ids,source:"synthetic",range:[.999,1.001]})
  for(const sign of [1,-1]){
    const v={...q,range_nm:sign===1?[42000,45000]:[-45000,-42000],
      channels:q.channels.map(c=>({...c,frames:c.frames.map(f=>({...f,phase_rad:f.phase_rad*sign}))}))}
    const single=solve({...v,wavelength_scales:[group(ids)]})
    const split=solve({...v,wavelength_scales:ids.map(id=>group([id]))})
    const has=(r,d)=>r.regions_nm.some(([a,b])=>a<=sign*d&&b>=sign*d)
    check(single.regions_nm.length===1&&split.regions_nm.length===9)
    for(const scale of [.999,1,1.001])check(has(single,43650*scale))
    check(!has(single,43340)&&has(split,43340))
  }
  for(const groups of [[group(ids.slice(0,1))],[group(ids),group(ids)],[{...group(ids),range:[0,1]}]]){
    let refused=false
    try{solve({...q,wavelength_scales:groups})}catch{refused=true}
    check(refused)
  }
}
