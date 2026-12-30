'use strict'
const solve=require('../os_photonics/voxfocus.cjs')
const voxel=require('../os_photonics/voxeliter.cjs')
const input=require('../os_photonics/examples.cjs').voxfocus
const close=(x,y,t)=>{if(!(Math.abs(x-y)<t))throw Error('focus '+x+' vs '+y)}
const c=Math.sqrt(1-input.na**2),omega=2*Math.PI*(1-c)
const plane=voxel(input.device)
for(const basis of ['x','radial','azimuthal']) {
  const result=solve({...input,basis,radial:10})
  const x=basis==='x'?Math.sqrt(omega)*(3+c)/4:0
  const z=basis==='radial'?-Math.PI*(Math.acos(c)-input.na*c)/Math.sqrt(omega):0
  close(result.incident_origin[0][0],x,1e-12)
  close(result.incident_origin[2][0],z,1e-12)
  const scale=input.power_W*(x*x+z*z)/input.device.wavelength_nm**2
  close(result.absorbed_W,scale*plane.absorption_nm2,1e-17)
  close(result.reflected_W,.5*scale*plane.scattering_nm2,1e-17)
  close(result.balance_error_W,0,1e-16)
}
const device={...input.device,cells:[...input.device.cells,{ijk:[1,0,1],n:[1.2,.01]}],
  interaction:'fft'}
const first=solve({...input,device,charge:1,fields:true,radial:10})
const focus_nm=[23,11,-17]
const shifted=solve({...input,device:{...device,origin_nm:focus_nm},charge:1,focus_nm,radial:10})
close(first.absorbed_W,shifted.absorbed_W,1e-17)
close(first.collected_W,shifted.collected_W,1e-16)
close(first.absorbed_W,first.cells.reduce((s,c)=>s+c.power_W,0),1e-18)
close(first.balance_error_W,0,1e-14)

{
  const device={...input.device,cells:[...input.device.cells,{ijk:[1,0,0],n:1.6},
    {ijk:[0,2,1],n:[1.7,.08]}]}
  const r=solve({...input,device,momentum:true,fields:true,focus_nm:[120,-75,25],
    basis:'x',radial:16,azimuth:24})
  for(let j=0;j<3;j++){
    const f=r.angular.reduce((s,a)=>s+a.direction[j]*(input.power_W*a.weight_sr*
      a.incident.reduce((v,[x,y])=>v+x*x+y*y,0)-a.watts),0)/299792458
    close(r.momentum.force_N[j],f,1e-26)
    close(r.momentum.scattering_first_W[j],r.momentum.angular_first_W[j],1e-20)
  }
  const isolated=solve({...input,momentum:true})
  close(Math.hypot(...isolated.momentum.scattering_first_W),0,1e-30)
}

{
  const inner_na=.4,top=Math.sqrt(1-inner_na**2)
  const pupil={inner_na,na:input.na,basis:'radial'}
  const a=solve({...input,...pupil,matched:true,radial:14,receiver:{...pupil,source:'synthetic'}})
  close(a.solid_angle_sr,2*Math.PI*(top-c),1e-14)
  close(a.incident_origin[2][0],-Math.PI*(Math.acos(c)-input.na*c-
    Math.acos(top)+inner_na*top)/Math.sqrt(a.solid_angle_sr),1e-13)
  close(a.central_W/a.scattered_W,(2-3*top+top**3)/4,1e-13)
  close(a.balance_error_W,0,1e-16)
  close(a.receiver.power_W,a.matched.reverse.power_W,1e-20)
  const fractions=[]
  for(const diameter_cells of [3,5]){
    const device={wavelength_nm:532,sphere:{diameter_cells,n:[1.5,.01],radius_nm:60}}
    const r=solve({...input,...pupil,device,focus_nm:[0,0,-500],momentum:true,radial:14,matched:true,
      detector:{side:'backward',inner_na,na:.8}})
    const target=require('../os_photonics/miefocus.cjs')({
      ...require('../os_photonics/examples.cjs').miefocus,...pupil,axial_scan_nm:[500]
    }).axial[0].force_N
    if(!(target>0&&r.momentum.recoil_grid_change_N<1e-26))throw Error('annular momentum')
    close(r.detector.power_W,119.043e-9,7e-10)
    close(r.matched.reverse.power_W,86.721e-9,5e-10)
    if(r.detector.azimuthal_W>1e-17)throw Error('cross polarization')
    fractions.push(Math.abs(r.momentum.force_N[2]/target-1))
  }
  if(!(fractions[1]<fractions[0]&&fractions[1]<.01))throw Error('annular voxel refinement')
}

{
  const q={...input,inner_na:.4,basis:'x',radial:12,device,charge:1,focus_nm}
  const ref=solve(q)
  for(const [inner_na,na] of [[0,1],[.2,.6],[.4,.8]]){
    const r=solve({...q,detector:{side:'forward',inner_na,na}})
    const d=r.detector
    close(r.absorbed_W,ref.absorbed_W,1e-24)
    close(d.meridional_W+d.azimuthal_W,d.power_W,1e-16)
    close(d.direct_W+d.scattered_W+d.interference_W,d.power_W,1e-16)
    if(na===1){
      close(d.interference_W,-r.extinction_W,1e-16)
      close(d.power_W,r.transmitted_W,1e-16)
    }else if(na===.8)close(d.power_W,r.collected_W,1e-16)
    else close(d.direct_W,input.power_W*(Math.sqrt(.84)-.8)/(Math.sqrt(.84)-.6),1e-16)
  }
}

// One isotropic site at the focus. Opposite charge-2 drives give
// conjugate circular dipoles up to the common complex material factor.
for(const charge of [0,2,-2]){
  const q={...input,basis:'x',charge,radial:14,detector:{side:'backward',na:1}}
  const d=solve(q).detector
  const local=d.local_stokes_W.map(v=>v/d.power_W)
  const exit=d.collimated_stokes_W.map(v=>v/d.power_W)
  for(const v of [local,exit]){
    close(v[0],1,1e-13)
    close(v[2],0,1e-13)
    close(v[3],charge*3/8,1e-13)
  }
  close(local[1],-.5,1e-13)
  close(exit[1],charge?0:7/8,1e-13)
}

{
  const t=Math.SQRT1_2
  const a=[[t,0],[0,-t]],b=[[.6,0],[0,.8]]
  const source={na:.72,basis:a,focus_nm:[21,-19,37],source:'synthetic'}
  const probe={na:.69,basis:b,focus_nm:[-33,1,2],source:'synthetic'}
  const read=(x,y)=>solve({...input,device,...x,receiver:y,radial:12}).receiver.amplitude
  const u=read(source,probe),v=read(probe,source)
  const w=read({...source,basis:[[0,t],[t,0]]},probe)
  if(Math.hypot(...u)<1e-7)throw Error('unresolved complex overlap')
  close(u[0],v[0],1e-12)
  close(u[1],v[1],1e-12)
  close(w[0],-u[1],1e-12)
  close(w[1],u[0],1e-12)
  for(const basis of [[[1,0],[1,0]],[[0,0],[0,0]],[1,0]]){
    let rejected=false
    try{solve({...input,basis})}catch{rejected=true}
    if(!rejected)throw Error('invalid Jones pair')
  }
}

// Independent one-layer characteristic matrix at sin(theta)=.7.
// Charge +2 produces a circular dipole. On return (A,B) ∝ (−mu,i).
{
  const v=.7,mu=Math.sqrt(1-v*v),q=Math.sqrt(4-v*v),d=92
  const delta=2*Math.PI*d*q/input.device.wavelength_nm
  function amplitude(y,h){
    const x=Math.cos(delta),z=.5*(h/y+y/h)*Math.sin(delta)
    return [x/(x*x+z*z),z/(x*x+z*z)]
  }
  const [a,b]=amplitude(1/mu,4/q),[e,f]=amplitude(mu,q)
  const coating={source:'synthetic',substrate_n:1,layers:[{n:2,thickness_nm:d}]}
  const detector={side:'backward',inner_na:v-1e-5,na:v+1e-5,coating}
  const r=solve({...input,charge:2,basis:'x',detector,radial:14}).detector
  const S=r.filtered.local_stokes_W.map(x=>x*(1+mu*mu)/r.power_W)
  close(S[0],mu*mu*(a*a+b*b)+e*e+f*f,1e-9)
  close(S[2],2*mu*(a*f-b*e),1e-9)
  close(S[3],2*mu*(a*e+b*f),1e-9)
  close(r.filtered.balance_error_W,0,1e-24)
  const glass={...coating,substrate_n:1.5,layers:[{n:[2,.01],thickness_nm:d}]}
  const broad=solve({...input,detector:{side:'forward',na:1,coating:glass}}).detector
  if(!(broad.filtered.absorbed_W>0))throw Error('missing detector heat')
  close(broad.filtered.balance_error_W,0,1e-16)
}

{
  const t={source:'synthetic',kind:'synthetic',incident_n:1,wavelength_nm:532,
    interpolation:'linear',rows:[[0,1,1],[45,1,1],[90,1,1]],analyzer:[0,0,1]}
  const get=(charge,power_table)=>solve({...input,charge,basis:'x',radial:12,
    detector:{side:'backward',na:1,power_table}}).detector
  for(const [charge,table,low,high] of [[0,t,.5,.5],[2,t,.125,.875],
    [0,{...t,analyzer:[1,0,0]},9/16,15/16]]){
    const d=get(charge,table)
    close(d.power_only.transmitted_W/d.power_W,1,1e-13)
    close(d.power_only.analyzed_W[0]/d.power_W,low,1e-13)
    close(d.power_only.analyzed_W[1]/d.power_W,high,1e-13)
  }
  // Axial dipole with Tp(theta)=theta/(pi/2), Ts=0. Integrate
  // theta sin^3(theta) over a hemisphere independently.
  const d=solve({...input,basis:'radial',radial:14,detector:{side:'backward',na:1,
    power_table:{...t,rows:[[0,0,0],[90,1,0]]}}}).detector
  close(d.power_only.transmitted_W/d.power_W,7/(3*Math.PI),1e-13)
  for(const change of [{wavelength_nm:550},{rows:[[1,1,1],[90,1,1]]},
    {rows:[[0,1,1],[89,1,1]]},{rows:[[0,1,1],[90,2,1]]},{analyzer:[0,0,0]}]){
    let rejected=false
    try{get(0,{...t,...change})}catch{rejected=true}
    if(!rejected)throw Error('incomplete power data')
  }
}

{
  const table={source:'synthetic',kind:'synthetic',incident_n:1,wavelength_nm:532,
    interpolation:'linear',rows:[[0,1,[0,1]],[90,1,[0,1]]],analyzer:[0,0,1],
    bounds_source:'synthetic passive range'}
  const get=power_table=>solve({...input,charge:2,basis:'x',radial:16,
    detector:{side:'backward',na:1,power_table}}).detector
  const d=get(table),p=d.power_only
  close(p.transmitted_range_W[0]/d.power_W,.25,1e-12)
  close(p.transmitted_range_W[1]/d.power_W,1,1e-12)
  if(!(p.analyzed_W[0]/d.power_W>.0032&&p.gap_W/d.power_W<.0001))throw Error('shared knots')
  for(const y of [0,.5,.9,1])for(const z of [0,.1,.5,1]){
    const r=get({...table,rows:[[0,1,y],[90,1,z]]}).power_only
    if(r.analyzed_W[0]<p.analyzed_W[0]-1e-24||r.analyzed_W[1]>p.analyzed_W[1]+1e-24)
      throw Error('candidate outside interval')
  }
  for(const change of [{bounds_source:''},{rows:[[0,[1,0],1],[90,1,1]]}]){
    let rejected=false
    try{get({...table,...change})}catch{rejected=true}
    if(!rejected)throw Error('invalid power bounds')
  }
}

{
  const detector={side:'backward',na:.9,inner_na:.1,
    coating:{source:'synthetic',layers:[],substrate_n:1.52},
    vignetting:{source:'control',max_lost_fraction:.2}}
  const q={...input,radial:5,detector}
  const v=solve(q).detector.filtered.vignetting
  // Enumerate every vertex of the five-band box cut by the power budget.
  const total=v.rows.reduce((s,r)=>s+r.incident_W,0)
  const feasible=[]
  for(let bits=0;bits<32;bits++)for(let free=-1;free<5;free++){
    let watts=0,power=0
    v.rows.forEach((r,j)=>{
      if(j!==free&&(bits&(1<<j))){watts+=r.incident_W;power+=r.transmitted_W}
    })
    if(free>=0){
      const f=(.8*total-watts)/v.rows[free].incident_W
      if(f<0||f>1)continue
      watts+=f*v.rows[free].incident_W
      power+=f*v.rows[free].transmitted_W
    }
    if(watts>=.799999999999*total)feasible.push(power/watts)
  }
  close(v.low.fraction,Math.min(...feasible),1e-12)
  close(v.high.fraction,Math.max(...feasible),1e-12)
  const dark=solve({...q,device:{...input.device,cells:[{ijk:[0,0,0],n:1}]}})
  if(dark.detector.filtered.vignetting.status!=='dark')throw Error('empty aperture')
}
