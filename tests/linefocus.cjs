'use strict'
const focus=require('../os_photonics/linefocus.cjs')
const sample=require('../os_photonics/examples.cjs').linefocus
function check(ok) {if(!ok)throw Error('focused line')}
const pupil=[{range_deg:[-45,0],amplitude:[1,0]},{range_deg:[0,45],amplitude:[-1,0]}]
for (const polarization of ['TE','TM']) {
  const device={...sample.device,polarization}
  const vacuum=focus({...sample,device:{...device,indices:[[1]]},pupil})
  check(Math.abs(vacuum.collected_W/sample.power_W-4/9)<1e-12)
  check(Math.abs(vacuum.balance_error_W)<1e-16)
  const dark=focus({...sample,device:{...device,indices:[[[1.25,.05]]]},pupil})
  // Odd Hy vanishes at the center but Ez does not.
  check(polarization==='TE'?dark.absorbed_W<1e-25:dark.absorbed_W>1e-9)
  const result=focus({...sample,device})
  const fine=focus({...sample,device,panels:64})
  check(Math.abs(fine.collected_W-result.collected_W)<3e-9)
  check(Math.abs(result.flux_balance_error_W)<1e-13)
  check(Math.abs(result.balance_error_W-result.extinction_W+
    result.scattered_W+result.absorbed_W)<1e-16)
  check(Math.abs(result.balance_error_W)>1e-8)
  const full=focus({...sample,device,collection_deg:[-90,90]})
  check(full.absorbed_W===result.absorbed_W && Math.abs(full.transmitted_W-full.collected_W)<1e-16)
  // A shrinking aperture tends to the independent single incidence drive.
  const narrow=focus({...sample,device,pupil:[{range_deg:[-1e-4,1e-4],amplitude:[2,1]}]})
  const single=require('../os_photonics/open2d.cjs')(device)
  const width=single.absorption_nm*2e-4*Math.PI/180/device.wavelength_nm
  check(Math.abs(narrow.absorbed_W/sample.power_W/width-1)<1e-7)
}
