'use strict'
const solve=require('../os_photonics/criticalbeam.cjs')
const q={"task":"criticalbeam","source":"synthetic","stack":{"incident_n":1.5,"substrate_n":1,"wavelength_nm":600,"polarization":"s","angle_deg":41.810314895778596},"waist_nm":30000,"panels":64}
function near(x,y,t){
  if(!(Math.abs(x-y)<=t))throw Error(x+' vs '+y)
}
for(const polarization of ['s','p']){
  const stack={...q.stack,polarization}
  const out=solve({...q,stack,distance_nm:1e5})
  // Independent bare interface formulas. Use p=1±u² (index units)
  // and midpoint quadrature. The reflected phase derivative above
  // critical has an integrable inverse square-root singularity.
  const k=2*Math.PI/600,sigma=1/(k*q.waist_nm)
  const n=16384,step=Math.sqrt(8*sigma)/n
  let power=0,mass=0,first=0,drift=0
  for(let i=0;i<n;i++){
    const u=(i+.5)*step
    for(const s of [-1,1]){
      const p=1+s*u*u,a=Math.sqrt(2.25-p*p),b=u*Math.sqrt(2+s*u*u)
      const w=2*u*Math.exp(-.5*(u*u/sigma)**2)
      const v=polarization==='s'?b:2.25*b
      const R=s>0?1:((a-v)/(a+v))**2
      mass+=w
      power+=w*R
      drift+=w*R*p/a
      if(s>0)first+=w*2*p/(a*b*k)*(polarization==='s'?1:2.25/(3.25*p*p-2.25))
    }
  }
  near(out.R,power/mass,2e-8)
  near(out.shift_nm,first/power,.0001)
  near(out.centroid_nm,(first+1e5*drift)/power,.0001)
  near(out.above_critical,.5,1e-12)
  const reverse=solve({...q,stack:{...stack,angle_deg:-stack.angle_deg}})
  near(reverse.shift_nm,-out.shift_nm,1e-8)
  near(solve({...q,stack:{...stack,angle_deg:40}}).shift_nm,0,1e-12)
  const coating=solve({...q,stack:{...stack,layers:[{n:[1.25,.03],thickness_nm:104}]}})
  near(coating.R+coating.T+coating.A,1,1e-12)
}

// Near one full turn per fine angular increment, two per coarse.
{
  const alias={"task":"criticalbeam","source":"synthetic","stack":{"incident_n":1.5,"substrate_n":1,"wavelength_nm":600,"polarization":"s","angle_deg":48,"layers":[{"n":1.5,"thickness_nm":67888865.53988719}]},"waist_nm":3000000,"panels":64}
  const r=solve(alias)
  const d=alias.stack.layers[0].thickness_nm
  const geometric=2*d*Math.tan(48*Math.PI/180)
  near(r.shift_nm-geometric,431,.5)
  near(r.interface_shift_nm,430.649,.001)
  near(r.centroid_nm,150796878.5294,.001)
  const mismatch=solve({...alias,stack:{...alias.stack,layers:[{n:1.5001,thickness_nm:d}]}})
  if(!(mismatch.phase_step_rad>6&&mismatch.status==='unresolved'))throw Error('bulk alias')
}

// A symmetric guide behind a tunneling gap. Phase match a TE
// guide pole midway between fine-grid rays, not at a sample.
{
  const guide={"task":"criticalbeam","source":"synthetic","stack":{"incident_n":1.5,"substrate_n":1,"wavelength_nm":600,"polarization":"s","angle_deg":48,"layers":[{"n":1,"thickness_nm":2000},{"n":1.6,"thickness_nm":328.9436791166706}]},"waist_nm":30000,"panels":64}
  const p=1.5*Math.sin(48*Math.PI/180)+600/(2*Math.PI*30000*16)
  const q=Math.sqrt(1.6**2-p*p)
  near(q*2*Math.PI*guide.stack.layers[1].thickness_nm/600,
    Math.PI+2*Math.atan(Math.sqrt(p*p-1)/q),1e-13)
  const r=solve(guide)
  if(!(r.position_change_nm<.001&&r.phase_step_rad<.05&&r.status==='unresolved'&&
       r.unresolved_p.some(([a,b])=>a<=p&&p<=b)))throw Error("missed guide resonance")
  const adaptive=solve({...guide,turn_budget:512,receivers_nm:[430,75000]}).winding
  const [nearFace,far]=adaptive.receivers
  if(!(nearFace.power[0]>.82&&far.power[1]<.031))throw Error('centroid mistaken for modal alignment')
  const [xmin,xmax]=nearFace.competitive_nm
  if(!(xmin<0&&xmax<11000&&far.competitive_nm===null))throw Error('receiver location')
  near(Math.exp(-.5*((xmax-430)/guide.waist_nm)**2),2*nearFace.power[0]-1,1e-12)
  const reverse=solve({...guide,turn_budget:512,stack:{...guide.stack,angle_deg:-48}}).winding
  const bare=solve({...guide,turn_budget:512,receivers_nm:[75000],stack:{...guide.stack,layers:[]}})
  // Direct midpoint quadrature of bare TE reflection, with the
  // carrier phase referenced to the center of the receiver.
  const sample=bare.winding.receivers[0]
  let real=0,imag=0,mass=0
  for(let j=0;j<8192;j++){
    const u=(j+.5)/512-8,w=Math.exp(-u*u/2)
    const p=1.5*Math.sin(48*Math.PI/180)+u*600/(2*Math.PI*30000)
    const phi=u*2.5-2*Math.atan2(Math.sqrt(p*p-1),Math.sqrt(2.25-p*p))
    real+=w*Math.cos(phi)
    imag+=w*Math.sin(phi)
    mass+=w
  }
  if(Math.hypot(real/mass-sample.estimate[0],imag/mass-sample.estimate[1])>
    sample.amplitude_radius)throw Error('bare modal power')
  near(adaptive.turns-bare.winding.turns,1,2e-8)
  near(adaptive.turns+reverse.turns,0,1e-7)
  const [lo,hi]=adaptive.interface_shift_nm
  if(!(74000<lo&&lo<75000&&76000<hi&&hi<77000))throw Error("expected finite resonance shift")
  near(lo,-reverse.interface_shift_nm[1],.01)
  const [a,b]=bare.winding.interface_shift_nm
  if(!(a<bare.shift_nm&&bare.shift_nm<b))throw Error("Fresnel outside phase interval")
  if(solve({...guide,turn_budget:32}).winding.status!=='unresolved')throw Error('phase budget')
  const fine=solve({...guide,panels:128})
  if(Math.abs(fine.shift_nm-r.shift_nm)<90)throw Error("expected alias on shifted sampling")
}
