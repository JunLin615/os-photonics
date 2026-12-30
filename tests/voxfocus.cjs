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
