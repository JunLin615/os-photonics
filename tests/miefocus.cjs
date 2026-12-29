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
