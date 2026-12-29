'use strict'
const delay=require('../os_photonics/delay.cjs')
function near(a,b,tol){if(!Number.isFinite(a)||Math.abs(a-b)>tol)throw Error(JSON.stringify([a,b,tol]))}
const base={wavelength_nm:600,substrate_n:1,polarization:'s',layers:[{thickness_nm:6e6,n:1}]}
const local=q=>delay({...q,method:"local"})
near(delay(base).t.gd_fs,0,1e-6)
near(local(base).t.gd_fs,6e6/299.792458,1e-9)
near(local(base).t.gdd_fs2,0,1e-15)
if(local(base).r.status!=="undefined_phase")throw Error("matched reflection")
// n=A+B lambda => propagation phase linear in omega with slope A d/c.
const n={source:"synthetic",samples:[[500,1.6,0],[700,1.4,0]]}
const matched={...base,incident_n:n,substrate_n:n,layers:[{n,thickness_nm:4000}],angle_deg:35}
near(local(matched).t.gd_fs,2.1*4000*Math.cos(35*Math.PI/180)/299.792458,1e-10)
near(local(matched).t.gdd_fs2,0,1e-10)
if(local({...matched,wavelength_nm:500}).t.status!=="material_knot")throw Error("knot")
const sell={model:"sellmeier",source:"synthetic",valid_nm:[500,700],terms:[[1,40000]]}
const loss={model:"lorentz",source:"synthetic",valid_nm:[500,700],terms:[[.3,510,.17]]}
for(const polarization of ['s','p']){
  const q={...base,polarization,incident_n:sell,angle_deg:51,substrate_n:1.7,
    layers:[{n:1,thickness_nm:70},{n:loss,thickness_nm:120},{n,thickness_nm:90}]}
  const a=local(q),b=delay({...q,relative_step:.0002})
  for(const key of ['r','t']){
    near(a[key].gd_fs,b[key].gd_fs,2e-5)
    near(a[key].gdd_fs2,b[key].gdd_fs2,2e-4)
  }
}

// Dispersive bare exit. Differentiating 2/(1+n) alone misses
// the frequency-dependent power normalization sqrt(n).
const bare=local({...base,layers:[],substrate_n:n})
near(bare.t.power_log_amplitude_slope_fs,.6*(.5/1.5-1/2.5)/bare.omega_rad_per_fs,1e-12)
near(bare.r.power_log_amplitude_slope_fs,.6*(1/.5-1/2.5)/bare.omega_rad_per_fs,1e-12)
