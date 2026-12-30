'use strict'
const mie=require('../os_photonics/miefocus.cjs')
const example=require('../os_photonics/examples.cjs').miefocus
const close=(x,y,t)=>{if(!(Math.abs(x-y)<t))throw Error('focused Mie check')}
const c=.6,theta=Math.acos(c),omega=2*Math.PI*(1-c)
for(const basis of ['radial','azimuthal']) {
  const input={...example,basis}
  const dipole=mie({...input,max_order:1})
  const amplitude=Math.sqrt(3/(8*Math.PI))*Math.PI*(theta-.8*c)/Math.sqrt(omega)
  close(dipole.modes[0].coefficient,amplitude,1e-14)
  close(dipole.reflected_W,dipole.scattered_W/2,1e-17)
  const full=mie(input)
  const extra=mie({...input,nodes:48,max_order:full.max_order+4})
  for(const key of ['scattered_W','absorbed_W','reflected_W','collected_W'])
    close(full[key],extra[key],1e-15)
  close(full.balance_error_W,0,1e-16)
  close(full.modal_error_W,0,1e-16)
  close(mie({...input,n:1.5}).absorbed_W,0,1e-17)
  close(mie({...input,n:1}).scattered_W,0,1e-17)
}

for(const basis of ['radial','azimuthal']) {
  for(const background_n of [1,1.33]) {
    const input={...example,basis,background_n,radius_nm:230,n:[1.54,.13]}
    const a=mie({...input,interior_nodes:20}).inside
    const b=mie({...input,interior_nodes:30}).inside
    close(a.error_W/a.total_W,0,1e-11)
    close(a.centroid_z_nm,b.centroid_z_nm,1e-10)
    close(a.rms_rho_nm,b.rms_rho_nm,1e-10)
  }
  // In the Rayleigh limit radial deposition is uniform and azimuthal
  // deposition is proportional to rho², averaged over the ball.
  const tiny=mie({...example,radius_nm:.1,basis,interior_nodes:12}).inside
  close(tiny.rms_rho_nm/.1,Math.sqrt(basis==='radial'?2/5:4/7),1e-6)
  close(tiny.centroid_z_nm,0,1e-5)
}

for(const basis of ['radial','azimuthal']){
  const input={...example,basis,axial_scan_nm:[-700,0,700]}
  const dip=mie({...input,max_order:1})
  close(dip.axial[1].scattering_first_W,0,1e-18)
  close(dip.axial[1].extinction_first_W/dip.extinction_W,
    2*.8**3/(3*(theta-.8*c)),1e-12)
  const full=mie(input)
  const fine=mie({...input,nodes:48,max_order:full.max_order+4})
  close(full.axial[1].absorbed_W,full.absorbed_W,1e-19)
  for(const [i,r] of full.axial.entries()){
    close(r.force_N,r.angular_force_N,1e-26)
    close(r.force_N,fine.axial[i].force_N,1e-26)
    close(r.balance_error_W,0,1e-17)
  }
  close(full.axial[0].absorbed_W,full.axial[2].absorbed_W,1e-19)
  if(!(full.axial[0].force_N>0&&full.axial[2].force_N<0))throw Error('axial phase sign')
}

for(const basis of ['radial','azimuthal']){
  const q={...example,basis,axial_bracket_nm:[0,500]}
  const b=mie(q).axial_bracket
  if(b.status!=='unique_discrete'||!b.restoring)throw Error('axial bracket')
  const [x,y]=b.root_nm
  const direct=mie({...example,basis,axial_scan_nm:[0,500,x-.001,y+.001]}).axial
  for(let i=0;i<2;i++)close(direct[i].force_N,b.endpoint_N[i],1e-26)
  if(!(direct[2].angular_force_N>0&&direct[3].angular_force_N<0))throw Error('root sign')
  const slope=(direct[3].force_N-direct[2].force_N)/(y-x+.002)
  if(!(slope>=b.slope_N_nm[0]&&slope<=b.slope_N_nm[1]))throw Error('slope range')
  if(mie({...q,n:1}).axial_bracket.status!=='unresolved')throw Error('dark object')
}

for(const basis of ['radial','azimuthal']){
  const q={...example,basis,axial_bracket_nm:[0,500]}
  const coarse=mie({...q,nodes:8}).axial_bracket
  const mid=mie({...q,nodes:12}).axial_bracket
  const high=mie({...q,nodes:48}).axial_bracket
  if(coarse.status!=='unique_discrete'||coarse.continuous_pupil.status!=='unresolved')
    throw Error('coarse pupil overclaim')
  const b=mid.continuous_pupil
  if(b.status!=='unique_fixed_order'||!(b.slope_N_nm[1]<0&&b.root_nm[0]<high.root_nm[0]&&
    b.root_nm[1]>high.root_nm[1]))throw Error('continuous pupil bracket')
  mid.endpoint_N.forEach((v,j)=>close(v,high.endpoint_N[j],b.error.force_N))
}

for(const basis of ['radial','azimuthal']){
  const q={...example,basis,axial_bracket_nm:[0,500]}
  const low=mie({...q,max_order:4}).axial_bracket.full_series
  const high=mie({...q,max_order:11}).axial_bracket
  if(low.status!=='unique_series'||!(low.root_nm[0]<high.root_nm[0]&&
    high.root_nm[1]<low.root_nm[1]))throw Error('omitted orders')
  if(mie({...q,max_order:1}).axial_bracket.full_series.status!=='unresolved')
    throw Error('single multipole overclaim')
  if(mie({...q,radius_nm:110}).axial_bracket.full_series.tail!==null)
    throw Error('tail out of domain')
  const terms=require('../os_photonics/mie.cjs')({...example,max_order:10}).terms
  for(const term of terms.slice(4)){
    if(Math.hypot(...(basis==='radial'?term.a:term.b))>low.tail.coefficient)
      throw Error('coefficient outside tail')
  }
}

// Annular pupil. The central forward disk receives scattered light only.
for(const basis of ['radial','azimuthal']){
  const q={...example,basis,inner_na:.4}
  const dipole=mie({...q,max_order:1})
  const u=Math.sqrt(1-.4**2),area=2*Math.PI*(u-c)
  const coefficient=Math.sqrt(3/(8*Math.PI))*Math.PI*
    (theta-.8*c-Math.asin(.4)+.4*u)/Math.sqrt(area)
  close(dipole.modes[0].coefficient,coefficient,1e-14)
  close(dipole.central_W/dipole.scattered_W,(2-3*u+u**3)/4,1e-14)
  const r=mie({...q,axial_scan_nm:[-500,500],interior_nodes:12})
  close(r.balance_error_W,0,1e-16)
  close(r.inside.total_W,r.absorbed_W,1e-16)
  for(const row of r.axial){
    close(row.balance_error_W,0,1e-16)
    close(row.angular_force_N,row.force_N,1e-26)
  }
  const scan={...q,axial_bracket_nm:[0,800]}
  const low=mie({...scan,max_order:4}).axial_bracket.full_series
  const high=mie({...scan,max_order:11,nodes:48}).axial_bracket
  if(low.status!=='unique_series'||!(low.root_nm[0]<high.root_nm[0]&&
    high.root_nm[1]<low.root_nm[1]))throw Error('annular root')
}
for(const inner_na of [-.1,.8,.81,null]){
  let rejected=false
  try{mie({...example,inner_na})}catch{rejected=true}
  if(!rejected)throw Error('invalid central stop')
}

for(const basis of ['radial','azimuthal']){
  const q={...example,inner_na:.4,basis,matched:true,axial_scan_nm:[-500,0,500]}
  const take=(side,inner_na=0,na=1)=>mie({...q,detector:{side,inner_na,na}})
  const forward=take('forward'),back=take('backward')
  close(forward.detector.power_W,forward.transmitted_W,1e-16)
  close(back.detector.power_W,back.reflected_W,1e-16)
  close(take('forward',0,.4).detector.power_W,forward.central_W,1e-17)
  const sliced=take('forward',.2,.6),receiver=take('backward',.4,.8)
  const fraction=(Math.sqrt(.84)-.8)/(Math.sqrt(.84)-.6)
  close(sliced.detector.direct_W,q.power_W*fraction,1e-16)
  for(const [j,row] of forward.axial.entries()){
    const a=row.detector,b=back.axial[j].detector,d=receiver.axial[j]
    close(a.power_W+b.power_W+row.absorbed_W,q.power_W,1e-16)
    close(a.interference_W,-row.absorbed_W-a.scattered_W-b.scattered_W,1e-16)
    if(!(d.matched.reverse.power_W<d.detector.power_W&&d.detector.power_W<b.power_W))
      throw Error('mode and angular collection')
  }
}
