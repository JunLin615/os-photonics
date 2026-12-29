"use strict"
const pulse=require("../os_photonics/pulse.cjs")
function check(x){if(!x)throw Error("pulse spectral centroid")}
const q={stack:{substrate_n:1,polarization:"p",layers:[{n:1,thickness_nm:50*299.792458}]},
  omega0_rad_fs:3,domega_rad_fs:Math.PI/20,amplitudes:Array(4).fill([1e-8,0]),
  spectral_moment:{source:"synthetic",incident_gd_fs:[0,0,0,0]}}
const r=pulse(q)
check(r.centroid.reflected.status==="dark"&&r.centroid.transmitted.outside_period)
check(Math.abs(r.centroid.transmitted.centroid_fs-50)<1e-12)
check(Math.abs(r.transmitted.peak_time_fs-10)<1e-12)
const table={source:"constant",samples:[[300,1,0],[2*Math.PI*299.792458/3,1,0],[900,1,0]]}
const knot=pulse({...q,stack:{...q.stack,substrate_n:table}}).centroid.transmitted
check(knot.status==="unresolved"&&knot.unresolved[0].bin===2)
for(const spectral_moment of [{},{source:"unknown",incident_gd_fs:[0,0]}]){
  let rejected=false
  try{pulse({...q,spectral_moment})}catch{rejected=true}
  check(rejected)
}