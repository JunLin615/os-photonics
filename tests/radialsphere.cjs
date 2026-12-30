'use strict'
const radial=require('../os_photonics/radialSphere.cjs')
const mie=require('../os_photonics/mie.cjs')
const coated=require('../os_photonics/coatedsphere.cjs')
const q={"wavelength_nm":532,"source":"synthetic","force_irradiance_W_m2":1000,"counter":{"amplitude":[0,1]},"layers":[{"outer_nm":142.08,"n":[1.5,0.01]}]}
function near(x,y,tol){if(!(Math.abs(x-y)<=tol))throw Error([x,y,tol].join(' '))}
const target=mie({wavelength_nm:532,radius_nm:142.08,n:[1.5,.01],max_order:12,
  force_irradiance_W_m2:1000,counter:q.counter}).standing
const a=radial({...q,steps:16}).standing,b=radial({...q,steps:64}).standing
near(b.longitudinal_N,target.longitudinal_N,1e-28)
near(b.scattered_first_nm2,target.scattered_first_nm2,.001)
if(Math.abs(a.longitudinal_N-target.longitudinal_N)<10*Math.abs(b.longitudinal_N-target.longitudinal_N))
  throw Error('Radial refinement failed')
const c=coated({wavelength_nm:532,core_radius_nm:32,radius_nm:60,
  core_n:[1.7,.03],shell_n:[1.3,.01]})
const result=radial({...q,counter:undefined,steps:64,
  layers:[{outer_nm:32,n:[1.7,.03]},{outer_nm:60,n:[1.3,.01]}]}).standing
for(const key of ['scattering_nm2','absorption_nm2'])near(result[key],c[key],3e-6)
for(const key of ['S1','S2'])for(let i=0;i<2;i++)
  near(result.angular[1][key][i],c.angular[1][key][i],1e-8)
const graded={"wavelength_nm":532,"source":"synthetic","force_irradiance_W_m2":1000,"counter":{"amplitude":[0,1]},"layers":[{"outer_nm":70,"n":[1.6,0.01]},{"outer_nm":142,"n":[1.6,0.01],"outer_n":[1.35,0.02]}],"task":"radialsphere"}
const split={...graded,layers:[graded.layers[0],{outer_nm:106,n:[1.6,.01],outer_n:[1.475,.015]},
  {outer_nm:142,n:[1.475,.015],outer_n:[1.35,.02]}]}
near(radial({...graded,steps:64}).standing.longitudinal_N,
     radial({...split,steps:64}).standing.longitudinal_N,2e-27)
for(const change of [{steps:0},{layers:[{outer_nm:10,n:1,outer_n:2}]},
                     {layers:[{outer_nm:100,n:[1,-.1]}]},{radius_nm:10}]){
  let rejected=false
  try{radial({...q,...change})}catch{rejected=true}
  if(!rejected)throw Error('Accepted unsupported profile')
}

const layer=radial({...q,counter:undefined,steps:64,
  layers:[{outer_nm:32,n:[1.7,.03]},{outer_nm:60,n:[1.3,.01]}]})
near(layer.layer_absorption_nm2[0],c.core_absorption_nm2,2e-6)
near(layer.layer_absorption_nm2[1],c.shell_absorption_nm2,2e-6)
const low=radial({...graded,steps:16}),fine=radial({...graded,steps:64})
near(fine.volume_minus_optical_nm2,0,1e-5)
if(Math.abs(low.volume_minus_optical_nm2)<100*Math.abs(fine.volume_minus_optical_nm2))
  throw Error('Unresolved radial power budget')
near(fine.layer_absorbed_W.reduce((s,w)=>s+w,0),fine.standing.absorption_nm2*1e-15,1e-20)
const weak=radial({...q,layers:[{outer_nm:60,n:1.4},{outer_nm:130,n:[1.5,1e-16]}]})
near(weak.layer_absorption_nm2[0],0,0)
if(!(weak.layer_absorbed_W[1]>0))throw Error('Expected positive shell heat')

const angles_deg=[135,45,135,0]
const off=radial({...q,angles_deg,steps:64})
const analytic=mie({...q,radius_nm:142.08,n:[1.5,.01],angles_deg}).standing
for(const [i,row] of off.standing.angular.entries()){
  near(row.angle_deg,angles_deg[i],0)
  for(const key of ['S1','S2'])for(let j=0;j<2;j++)
    near(row[key][j],analytic.angular[i][key][j],1e-8)
}
near(off.standing.longitudinal_N,b.longitudinal_N,0)
for(const bad of [null,45,[-1],[181],[NaN]]){
  let rejected=false
  try{radial({...q,angles_deg:bad})}catch{rejected=true}
  if(!rejected)throw Error('Invalid polar angle')
}

const slit=radial({...q,angles_deg,slit_half_deg:0}).standing
for(const [i,row] of slit.angular.entries())for(const key of ['S1','S2'])for(let j=0;j<2;j++)
  near(row[key][j],slit.slit.angular[i][key][j],1e-13)
// At order one each amplitude is affine in cos(theta).
const one=radial({...q,max_order:1,angles_deg:[60],slit_half_deg:30}).standing
const poles=radial({...q,max_order:1,angles_deg:[0,180]}).standing.angular
for(const key of ['S1','S2'])for(let j=0;j<2;j++){
  const a=poles[0][key][j],b=poles[1][key][j]
  near(one.slit.angular[0][key][j],(a+b)/2+(a-b)*.75/Math.PI,1e-13)
}
for(const bad of [-1,1,NaN,null]){
  let rejected=false
  try{radial({...q,slit_half_deg:bad})}catch{rejected=true}
  if(!rejected)throw Error('Slit crosses a pole')
}
