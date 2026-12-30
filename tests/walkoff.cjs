"use strict"
const run=require("../os_photonics/walkoff.cjs")
const plate=require("../os_photonics/backside.cjs")
const q=require("../os_photonics/examples.cjs").walkoff
function check(ok){if(!ok)throw Error("plate walkoff")}
function near(a,b,e=1e-10){check(Math.abs(a-b)<e)}
function angular(q,n){
  const {stack:s,waist_nm:w}=q
  let total=0,re=0,im=0,weight=0
  for(let i=0;i<n;i++){
    const u=16*((i+.5)/n-.5),p=Math.exp(-.5*u*u)
    const angle_deg=Math.asin(Math.sin(Math.PI/4)+u*s.wavelength_nm/(2*Math.PI*w))*180/Math.PI
    const a=plate.reflection({...s,angle_deg})
    weight+=p;total+=p*a.R;re+=p*a.reflectedMean[0];im+=p*a.reflectedMean[1]
  }
  return [total/weight,(re*re+im*im)/weight**2]
}
const a=run(q)
const b=angular(q,128),c=angular(q,256)
near(b[0],c[0]);near(b[1],c[1])
near(a.reflection.total,c[0],3e-6)
near(a.reflection.coupled,c[1],3e-6)
check(run({...q,returns:1}).status==="unresolved")
for(const polarization of ["p","s"])for(const coherence of [0,.6,1]){
  const stack={...q.stack,polarization,coherence}
  const z=run({...q,stack})
  near(z.residual,0)
  const reverse=run({...q,stack:{...stack,angle_deg:-45}})
  near(z.step_nm,-reverse.step_nm)
  near(z.transmission.coupled,reverse.transmission.coupled)
  if(!coherence)near(z.reflection.total,z.plane.R)
  const normal=run({...q,stack:{...stack,angle_deg:0,alpha_power_m_inv:30,
    layers:[{n:[1.6,.02],thickness_nm:100}],back_layers:[{n:[2,.1],thickness_nm:40}]}})
  near(normal.reflection.total,normal.plane.R)
  near(normal.transmission.coupled,normal.plane.T)
  near(normal.residual,normal.plane.A)
  const short=run({...q,stack,returns:2})
  for(const key of ["reflection","transmission"])for(const mode of ["total","coupled"])
    check(Math.abs(z[key][mode]-short[key][mode])<=short[key].truncation+1e-14)
}

const tight=run({...q,waist_nm:30000,angular_samples:512})
check(tight.status==="sampled"&&tight.angular.minus_rigid.matched_T<-.003)
check(run({...q,waist_nm:30000,angular_samples:128}).status==="unresolved")
const free=run({...q,stack:{...q.stack,substrate_n:1,angle_deg:0},
  waist_nm:10000,angular_samples:256})
near(free.angular.T,1)
near(free.angular.matched_T,1/Math.hypot(1,532*1e6/(2*Math.PI*1e8)),2.1e-5)
for(const polarization of ["s","p"]){
  const stack={...q.stack,polarization,exit_n:1.3,layers:[{n:[2,.04],thickness_nm:110}],
    back_layers:[{n:[1.6,.02],thickness_nm:50}]}
  const wide=run({...q,stack,waist_nm:1e10,angular_samples:64})
  near(wide.angular.matched_T,wide.plane.T,1e-7)
  near(wide.angular.matched_R,wide.plane.R,1e-7)
  near(wide.angular.A,wide.plane.A,1e-7)
  const shifted=run({...q,stack,angular_samples:256,transmission_x_nm:-q.waist_nm})
  check(shifted.angular.matched_T<.01)
}

// Vary physical thickness while keeping both receiving modes fixed.
for(const coherence of [0,.75,1]){
  const stack={...q.stack,coherence,layers:[{n:[1.85,.04],thickness_nm:90}]}
  const input={...q,stack,waist_nm:1150000,reflection_x_nm:190000,
    transmission_x_nm:750000,thickness_radius_nm:37}
  const r=run(input)
  for(let i=-12;i<=12;i++){
    const actual=run({...input,thickness_radius_nm:undefined,
      stack:{...stack,substrate_thickness_nm:stack.substrate_thickness_nm+i*37/12}})
    for(const name of ["reflection","transmission"])for(const key of ["total","coupled"]){
      const [lo,hi]=r[name].bounds[key],v=actual[name][key]
      check(v>=lo-1e-11&&v<=hi+1e-11)
    }
  }
}
const normal=run({...q,thickness_radius_nm:200,stack:{...q.stack,angle_deg:0}})
const fresnel=.04
check(normal.transmission.bounds.total[0]<=((1-fresnel)/(1+fresnel))**2)
near(normal.transmission.bounds.total[1],1)

for(const radius of [0,2,750]){
  const opts={...q,waist_nm:160000,angular_samples:96,transmission_x_nm:535000}
  const estimate=run({...opts,thickness_radius_nm:radius}).angular
  const [lo,hi]=estimate.matched_T_band
  if(!radius)near(lo,hi)
  for(const fraction of [-1,-.47,0,.3,1]){
    const value=run({...opts,stack:{...q.stack,substrate_thickness_nm:1e6+fraction*radius}})
    check(value.angular.matched_T>=lo-1e-11&&value.angular.matched_T<=hi+1e-11)
  }
}

// Direct field sum on a finite slit, overlapping coherent returns.
{
  const slit_nm=[110000,890000],w=1200000
  const opts={...q,slit_nm,waist_nm:w}
  const {coefficient,g}=plate.reflection(q.stack)
  const r=run(opts)
  const front=require("../os_photonics/film.cjs")(q.stack).r
  const N=512
  let sum=0
  for(let j=0;j<=N;j++){
    const x=slit_nm[0]+(slit_nm[1]-slit_nm[0])*j/N
    const env=i=>Math.exp(-(((x-i*r.step_nm)/w)**2))
    let [re,im]=front.map(v=>v*env(0)),[a,b]=coefficient
    for(let i=1;i<=24;i++){
      re+=a*env(i);im+=b*env(i)
      ;[a,b]=[a*g[0]-b*g[1],b*g[0]+a*g[1]]
    }
    sum+=(re*re+im*im)*(j===0||j===N?1:j%2?4:2)
  }
  near(r.reflection.slit.passed,sum*(slit_nm[1]-slit_nm[0])*Math.sqrt(2/Math.PI)/(3*N*w),1e-12)
  const reverse=run({...opts,slit_nm:[-890000,-110000],stack:{...q.stack,angle_deg:-45}})
  const bands=run({...opts,thickness_radius_nm:100})
  for(const side of ["reflection","transmission"]){
    near(reverse[side].slit.passed,r[side].slit.passed)
    const [lo,hi]=bands[side].bounds.passed
    for(let i=-10;i<=10;i++){
      const actual=run({...opts,stack:{...q.stack,substrate_thickness_nm:1e6+i*10}})
      check(actual[side].slit.passed>=lo-1e-12&&actual[side].slit.passed<=hi+1e-12)
    }
  }
}
const slitNormal=run({...q,slit_nm:[-150000,150000],stack:{...q.stack,angle_deg:0,coherence:0}})
near(slitNormal.transmission.slit.passed/slitNormal.transmission.total,.682689492137086,1e-13)

// Rebuild complex E and H at each surface point and integrate the
// real Poynting product. Offset slit, dissimilar media, oblique TM.
{
  const film=require("../os_photonics/film.cjs")
  const w=1800,d=730,stack={...q.stack,angle_deg:24,polarization:"p",
    substrate_thickness_nm:d,exit_n:1.24}
  const opts={...q,waist_nm:w,slit_nm:[170,1560],angular_samples:32,stack}
  const result=run(opts).angular
  const rays=[]
  let norm=0
  for(let i=0;i<64;i++){
    const u=16*((i+.5)/64-.5),a=Math.exp(-u*u/4)
    const s=Math.sin(24*Math.PI/180)+u*532/(2*Math.PI*w)
    const r=film({angle_deg:Math.asin(s)*180/Math.PI,wavelength_nm:532,polarization:"p",
      layers:[{n:1.5,thickness_nm:d}],substrate_n:1.24})
    const y=1.24**2/Math.sqrt(1.24**2-s*s)
    const E=a*(1-s*s)**.25
    rays.push([u/w,E*r.t[0],E*r.t[1],y])
    norm+=a*a
  }
  let sum=0
  const N=256
  for(let j=0;j<=N;j++){
    const x=170+1390*j/N
    let ex=0,ey=0,hx=0,hy=0
    for(const [k,a,b,y] of rays){
      const re=a*Math.cos(k*x)-b*Math.sin(k*x),im=a*Math.sin(k*x)+b*Math.cos(k*x)
      ex+=re;ey+=im;hx+=y*re;hy+=y*im
    }
    sum+=(ex*hx+ey*hy)*(j===0||j===N?1:j%2?4:2)
  }
  near(result.slit_T,sum*1390/(3*N)*16/(64*w*2*Math.PI*norm),1e-11)
  const length=2*Math.PI*64*w/16
  const period=run({...opts,slit_nm:[0,length]}).angular
  near(period.slit_R,period.R);near(period.slit_T,period.T)
  check(period.status==="unresolved")
}

{
  const config={...q,slit_nm:[380000,680000],angular_samples:64}
  const scan=run({...config,slit_shift_nm:[-50000,50000]}).angular
  for(const x of [-50000,-28111,0,13123,50000]){
    const direct=run({...config,slit_nm:config.slit_nm.map(v=>v+x)}).angular
    for(const key of ["slit_R","slit_T"]){
      const values=scan[key+"_shift_samples"],e=scan[key+"_shift_error"]
      const u=(x+50000)*128/1e5,i=Math.min(127,Math.floor(u))
      const linear=values[i]+(values[i+1]-values[i])*(u-i)
      check(Math.abs(linear-direct[key])<=e+1e-13)
    }
  }
  const grid=scan.slit_T_shift_samples
  check(Math.max(...grid)>Math.max(grid[0],grid[128])+.01)
}

{
  const film=require("../os_photonics/film.cjs")
  const test={"task":"walkoff","source":"synthetic plate","stack":{"wavelength_nm":532,"polarization":"s","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.1],"thickness_nm":90}],"back_layers":[{"n":1.27,"thickness_nm":110}]},"waist_nm":300000,"slit_nm":[200000,600000],"angular_samples":64,"slit_sensitivity":true}
  const clear=film({wavelength_nm:600,polarization:"s",substrate_n:1,
    layers:[{n:1,thickness_nm:1e7}],transmission_sensitivity:true})
  near(clear.dlogt_per_nm[0][0],0)
  near(clear.dlogt_per_nm[0][1],Math.PI/300)
  for(const pol of ["s","p"]){
    test.stack.polarization=pol
    const a=run(test).angular
    check(a.sensitivity_change_per_nm<1e-8)
    a.slit_T_per_nm.forEach((v,i)=>{
      function at(h){
        const u=JSON.parse(JSON.stringify(test))
        u.slit_sensitivity=false
        if(i===1)u.stack.substrate_thickness_nm+=h
        else u.stack[i===2?"back_layers":"layers"][0].thickness_nm+=h
        return run(u).angular.slit_T
      }
      near(v,(at(.01)-at(-.01))/.02,1e-10)
    })
  }
}

{
  const q={"task":"walkoff","source":"synthetic plate","stack":{"wavelength_nm":532,"polarization":"s","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":128,"slit_pair":{"source":"synthetic","offset_nm":300000,"fraction":0.5,"mu":[0,0],"radius":1}}
  const r=run(q).angular
  near(r.pair.incident.linear[0],Math.exp(-.5),1e-12)
  const moved=run({...q,slit_pair:undefined,slit_nm:q.slit_nm.map(v=>v-300000)}).angular
  near(r.pair.passed.base,(r.slit_T+moved.slit_T)/2)
  const same=run({...q,slit_pair:{...q.slit_pair,offset_nm:0,mu:[-.2,.1],radius:.5}}).angular
  for(const v of same.pair.transmission.range)near(v,r.slit_T)
  const dark=run({...q,slit_pair:{...q.slit_pair,offset_nm:0}}).angular
  check(dark.status==="unresolved"&&dark.pair.reason==="incident_cancellation")
  const disk=run({...q,slit_pair:{...q.slit_pair,mu:[.3,-.1],radius:.6}}).angular.pair
  const {incident,passed}=r.pair
  let low=Infinity,high=-Infinity
  for(let i=0;i<4096;i++){
    const a=2*Math.PI*i/4096,x=.3+.6*Math.cos(a),y=-.1+.6*Math.sin(a)
    const value=t=>t.base+x*t.linear[0]+y*t.linear[1]
    const v=value(passed)/value(incident)
    low=Math.min(low,v);high=Math.max(high,v)
  }
  near(low,disk.transmission.range[0],1e-7)
  near(high,disk.transmission.range[1],1e-7)
}

{
  const q={"task":"walkoff","source":"synthetic plate","stack":{"wavelength_nm":532,"polarization":"s","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":128,"slit_pair":{"source":"synthetic","offset_nm":300000,"fraction":0.5,"mu":[0,0],"radius":1}}
  const pair=range=>run({...q,slit_pair:{...q.slit_pair,reference:{source:"synthetic",range}}}).angular.pair
  const a=pair([.99,1.01]),b=pair([1.29,1.31])
  check(b.transmission.nominal===null)
  check(pair([1.9,2]).status==="inconsistent")
  const free=run(q).angular.pair
  pair([0,2]).transmission.range.forEach((v,i)=>near(v,free.transmission.range[i]))
  // The input overlap is real. For a fixed real part of mu the
  // extrema occur at opposite ends of its allowed imaginary chord.
  for(const [p,l,h] of [[a,.99,1.01],[b,1.29,1.31]]){
    let min=Infinity,max=-Infinity
    for(let i=0;i<=1024;i++){
      const input=l+(h-l)*i/1024,x=(input-1)*Math.exp(.5)
      for(const y of [-1,1]){
        const v=(p.passed.base+p.passed.linear[0]*x+
          p.passed.linear[1]*y*Math.sqrt(1-x*x))/input
        min=Math.min(min,v);max=Math.max(max,v)
      }
    }
    near(p.transmission.range[0],min)
    near(p.transmission.range[1],max)
  }
  const matched=run({...q,slit_pair:{...q.slit_pair,offset_nm:0,
    reference:{source:"synthetic",range:[.25,.5]}}}).angular
  for(const v of matched.pair.transmission.range)near(v,matched.slit_T)
}

{
  const base={"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":-80},{"layer":0,"delta_nm":30},{"layer":1,"delta_nm":12}]}
  for(const polarization of ["s","p"]) {
    const stack={...base.stack,polarization}
    const r=run({...base,stack}).angular
    base.slit_layer_steps.forEach(({layer,delta_nm},j)=>{
      const layers=stack.layers.map((v,i)=>i===layer?{...v,thickness_nm:v.thickness_nm+delta_nm}:v)
      const full=run({...base,slit_layer_steps:undefined,stack:{...stack,layers}}).angular
      near(r.slit_step_T[j],full.slit_T,1e-12)
    })
    if(polarization==="p")check(r.slit_step_T[2]>r.slit_T&&r.slit_T_per_nm[1]<0)
  }
  let rejected=false
  try {run({...base,slit_layer_steps:[{layer:0,delta_nm:-81}]})}catch(e){rejected=true}
  check(rejected)
}

{
  const base={"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":-80},{"layer":0,"delta_nm":30},{"layer":1,"delta_nm":12}]}
  const changes=[-1,.25,1,4].map(delta_nm=>({layer:0,delta_nm}))
  const r=run({...base,slit_layer_steps:changes}).angular
  check(run(base).angular.step_error[0]===null)
  check(r.step_error[1]>0&&r.step_error[1]<r.step_error[2]/16)
  for(let j=0;j<changes.length;j++){
    for(const t of [.1,.5,.85]){
      const layers=base.stack.layers.map((l,i)=>i?l:{...l,thickness_nm:l.thickness_nm+t*changes[j].delta_nm})
      const ref=run({...base,slit_layer_steps:undefined,stack:{...base.stack,layers}}).angular
      check(Math.abs(ref.slit_T-(1-t)*r.slit_T-t*r.slit_step_T[j])<r.step_error[j])
    }
  }
}

// Uniform and Poisson-weighted phase quadrature. Direct bare slab
// Fresnel amplitudes, then sum the finite-slit cross terms per realization.
{
  const pi=Math.PI, n=32,w=1500,width=2300,center=430,k=2*pi/532
  const q={source:"synthetic",waist_nm:w,slit_nm:[center-width/2,center+width/2],
    angular_samples:n/2,stack:{wavelength_nm:532,angle_deg:20,polarization:"s",
      substrate_n:2,substrate_thickness_nm:1200}}
  for(const mu of [0,.4]){
    const r=run({...q,stack:{...q.stack,coherence:mu}}).angular
    const sums=[0,0]
    for(let j=0;j<48;j++){
      const phase=2*pi*j/48
      const weight=(1-mu**2)/(1+mu**2-2*mu*Math.cos(phase))/48
      let norm=0
      const rows=Array.from({length:n},(_,i)=>{
        const u=16*((i+.5)/n-.5),s=Math.sin(pi/9)+u/(w*k),a=Math.sqrt(1-s*s),b=Math.sqrt(4-s*s)
        const f=(a-b)/(a+b),p=Math.exp(-u*u/2),h=Math.sqrt(p)
        const x=1200*k*b+phase/2,c=Math.cos(2*x),z=Math.sin(2*x)
        const re=1-f*f*c,im=-f*f*z,D=(re*re+im*im)/h
        const divide=(v,t)=>[(v*re+t*im)/D,(t*re-v*im)/D]
        norm+=p
        return [divide(f*(1-c),-f*z),divide((1-f*f)*Math.cos(x),(1-f*f)*Math.sin(x)),Math.sqrt(a)]
      })
      for(let i=0;i<n;i++)for(let l=0;l<n;l++){
        const delta=16*(i-l)/(n*w),z=delta*width/2
        for(let side=0;side<2;side++){
          const [a,b]=rows[i][side],[c,d]=rows[l][side]
          sums[side]+=weight*width*16/(2*pi*n*w*norm)*(z?Math.sin(z)/z:1)*
            rows[i][2]/rows[l][2]*((a*c+b*d)*Math.cos(delta*center)-(b*c-a*d)*Math.sin(delta*center))
        }
      }
    }
    near(r.slit_R,sums[0]);near(r.slit_T,sums[1]);near(r.T+r.R,1)
  }
}

{
  const q={"task":"walkoff","waist_nm":100000,"source":"synthetic","stack":{"substrate_n":3,"wavelength_nm":532,"substrate_thickness_nm":107.32360305776318,"coherence":0.5,"polarization":"s"},"angular_samples":64,"slit_nm":[-400000,400000],"slit_coherence":{"source":"synthetic","range":[0,1],"observed_T":[0.61,0.611]}}
  const r=run(q).angular.slit_coherence
  // Large-beam limit, R_interface=1/4. The Poisson-averaged Airy
  // maximum lies at mu=1/2 when cos(round trip)=16/65.
  for(const j of [0,20,64,106,128]){
    const h=j/512
    near(r.samples[j],.6*(1-h*h)/(1-2*h*16/65+h*h),3e-7)
  }
  check(r.possible.length===2&&r.possible[0][1]<.2&&r.possible[1][0]>.8)
  for(const mu of [.167,.825,1]){
    const value=run({...q,slit_coherence:undefined,stack:{...q.stack,coherence:mu}}).angular.slit_T
    const i=Math.min(127,Math.floor(128*mu)),f=128*mu-i
    near(value,(1-f)*r.samples[i]+f*r.samples[i+1],r.interpolation_error)
    if(mu<1)check(value>=.61&&value<=.611)
  }
  const impossible=run({...q,slit_coherence:{...q.slit_coherence,observed_T:[.65,.67]}})
  check(impossible.angular.slit_coherence.possible.length===0)
}

{
  const base={"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93},{"n":[2,0.03],"thickness_nm":50}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":2,"partner":{"layer":2,"delta_nm":-2}},{"layer":0,"delta_nm":2},{"layer":2,"delta_nm":-2}]}
  for(const polarization of ["s","p"]){
    const stack={...base.stack,polarization}
    const q={...base,stack},r=run(q).angular
    const step=q.slit_layer_steps[0],swap={...step.partner,partner:{layer:0,delta_nm:2}}
    const reversed=run({...q,slit_layer_steps:[swap]}).angular
    near(reversed.slit_step_T[0],r.slit_step_T[0],1e-12)
    check(Math.abs(r.slit_step_T[1]+r.slit_step_T[2]-r.slit_T-r.slit_step_T[0])>1e-6)
    check(r.step_error[0]>0&&r.step_error[0]<.05)
    for(const f of [.1,.35,.6,.95,1]){
      const layers=stack.layers.map((l,i)=>({...l,thickness_nm:l.thickness_nm+2*f*(1-i)}))
      const direct=run({...q,stack:{...stack,layers},slit_layer_steps:undefined}).angular
      near(direct.slit_T,(1-f)*r.slit_T+f*r.slit_step_T[0],f===1?1e-12:r.step_error[0])
    }
    for(const partner of [{layer:0,delta_nm:2},{layer:2,delta_nm:-51},null]){
      let rejected=false
      try{run({...q,slit_layer_steps:[{...step,partner}]})}catch(e){rejected=true}
      check(rejected)
    }
  }
}

{
  // With no interface contrast the sum thickness is the only variable.
  const q={"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93},{"n":[2,0.03],"thickness_nm":50}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":2,"partner":{"layer":2,"delta_nm":-2}},{"layer":0,"delta_nm":2},{"layer":2,"delta_nm":-2}]}
  q.stack.layers.splice(1,1)
  q.slit_layer_steps=[{layer:0,delta_nm:-30,partner:{layer:1,delta_nm:30}}]
  const r=run(q).angular
  near(r.slit_T,r.slit_step_T[0],1e-12)
  check(r.step_error[0]!==null&&r.step_error[0]<1e-12)
}

{
  const q={"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93},{"n":[2,0.03],"thickness_nm":50}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":2,"partner":{"layer":2,"delta_nm":-2}},{"layer":0,"delta_nm":2},{"layer":2,"delta_nm":-2}]}
  const table={source:"synthetic",samples:[[500,1.4,0],[564,1.5,0]]}
  const nominal=run(q).angular
  q.stack.layers[1].n=table
  const tabulated=run(q).angular
  near(nominal.slit_step_T[0],tabulated.slit_step_T[0],1e-13)
  table.samples[0][1]=1.6
  const revised=run(q).angular
  check(Math.abs(revised.slit_T-tabulated.slit_T)>1e-4)
  q.stack.layers[1].n=1.55
  near(run(q).angular.slit_step_T[0],revised.slit_step_T[0],1e-13)
}

{
  const q={"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93},{"n":[2,0.03],"thickness_nm":50}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":2,"partner":{"layer":2,"delta_nm":-2}},{"layer":0,"delta_nm":2},{"layer":2,"delta_nm":-2}]}
  q.slit_layer_steps=[{layer:0,delta_nm:-3.75,partner:{layer:2,delta_nm:3.75}}]
  const gap=run(q).angular.step_grid_gap[0]
  check(gap!==null&&gap<.001)
  for(const f of [0,.25,.72,1]){
    const layers=q.stack.layers.map((l,i)=>({...l,thickness_nm:l.thickness_nm+3.75*(i-1)*f}))
    const power=angular_samples=>run({...q,angular_samples,slit_layer_steps:undefined,
          stack:{...q.stack,layers}}).angular.slit_T
    check(Math.abs(power(64)-power(32))<=gap)
  }
  q.slit_layer_steps=[{layer:0,delta_nm:-60,partner:{layer:2,delta_nm:60}}]
  check(run(q).angular.step_grid_gap[0]===null)
}

{
  // Same donor, then reverse the increment, then change donor.
  const q={"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93},{"n":[2,0.03],"thickness_nm":50}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":2,"partner":{"layer":2,"delta_nm":-2}},{"layer":0,"delta_nm":2,"partner":{"layer":1,"delta_nm":-2}},{"layer":0,"delta_nm":-2,"partner":{"layer":1,"delta_nm":2}},{"layer":2,"delta_nm":-2,"partner":{"layer":1,"delta_nm":2}}]}
  const batch=run(q).angular
  q.slit_layer_steps.forEach(({layer,delta_nm,partner},j)=>{
    const layers=q.stack.layers.map(l=>({...l}))
    layers[layer].thickness_nm+=delta_nm
    layers[partner.layer].thickness_nm+=partner.delta_nm
    const direct=run({...q,stack:{...q.stack,layers},slit_layer_steps:undefined})
    near(batch.slit_step_T[j],direct.angular.slit_T,1e-12)
  })
}
