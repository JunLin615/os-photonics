'use strict'
const solve=require('../os_photonics/rectpupil.cjs')
const crystal=require('../os_photonics/crystalfocus.cjs')
const q=require('../os_photonics/examples.cjs').rectpupil
const stack={"layers":[{"principal_axes":[[0.8,0.6,0],[-0.36,0.48,0.8],[0.48,-0.64,0.6]],"principal_n":[[1.7,0.03],1.5,[1.6,0.01]],"thickness_nm":1250}]}
const close=(a,b)=>{if(!(Math.abs(a-b)<1e-10))throw Error('Unexpected overlap')}
const base=solve({...q,stack:{layers:[]}})
close(base.plate.eta,base.fine.eta)
close(base.plate.limit,base.fine.pixel_limit)
const a=solve({...q,stack}).plate
if(!(a.eta<a.phase_limit&&a.phase_limit<a.limit&&a.limit<base.plate.limit))
  throw Error('Expected distinct controls')
for(const [focus,expected] of [[q.focus,a.eta],[a.corrected_focus,a.phase_limit],[a.matched_focus,a.limit]]) {
  const w=crystal({...focus,wavelength_nm:q.wavelength_nm,stack,points_nm:[[0,0,0]]})
  const t=solve({...q,focus:{...focus,...w.pupil}})
  close(expected,t.fine.eta*w.transmitted_W/w.incident_W)
}
