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
