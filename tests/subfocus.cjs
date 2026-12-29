"use strict"
const run=require("../os_photonics/subfocus.cjs")
const plane=require("../os_photonics/substrate2d.cjs")
const q=require("../os_photonics/examples.cjs").subfocus
function check(x){if(!x)throw Error("substrate illumination")}
function near(x,y,tol=1e-9){check(Math.abs(x-y)<tol)}
const a=run(q)
near(a.upper.total,.02627602826)
check(a.upper.total<a.upper.background&&a.supercritical>0)
near(a.generation_W_m3.flat().reduce((s,x)=>s+x)*4e-16*q.length_y_m/a.absorbed_W,1)
for(const polarization of ["TE","TM"]){
  const device={...q.device,polarization}
  const ref=plane({...device,angle_deg:25})
  const narrow=run({...q,device,pupil:[{amplitude:[1,0],range_deg:[24.9995,25.0005]}]})
  const factor=.001*Math.PI/180/device.wavelength_nm
  near(narrow.absorbed/factor,ref.absorption_nm)
  near(narrow.upper.scattered/factor,ref.upper_nm)
  near(narrow.lower.scattered/factor,ref.lower_nm)
  near(narrow.supercritical/factor,ref.supercritical_nm)
  near(narrow.diagnostics.optical_theorem,0)
  // Focus exactly on one cell in a matched background. TE fields
  // add uniformly, TM fields acquire the angular mean of cos(theta).
  const one={...device,indices:[[[1.45,.02]]],substrate_n:1}
  const flat=run({...q,device:one})
  const width=Math.PI/2
  const projection=polarization==="TE"?1:2*Math.sin(width/2)/width
  near(flat.absorbed,plane(one).absorption_nm*width*projection**2/532)
  near(flat.upper.background,0)
  near(flat.supercritical,0)
}
const odd=run({...q,device:{...q.device,polarization:"TE"},
  pupil:[{amplitude:[1,0],range_deg:[-45,0]},{amplitude:[-1,0],range_deg:[0,45]}]})
near(odd.absorbed,0,1e-20)
check(run({...q,focus_nm:[1e5,0]}).status==="unresolved")
