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
// A matched spacer translates a Gaussian without changing its width.
const sigma=.06,chirp=75,offset=Array.from({length:128},(_,j)=>(j-64)*.01)
const query={...q,domega_rad_fs:.01,amplitudes:offset.map(x=>[Math.cos(chirp*x*x/2),
  Math.sin(chirp*x*x/2)].map(v=>v*1e-8*Math.exp(-.25*(x/sigma)**2))),
  spectral_moment:{source:"synthetic",incident_gd_fs:offset.map(x=>chirp*x),
    incident_log_amplitude_slope_fs:offset.map(x=>-x/(2*sigma**2))}}
const width=pulse(query).centroid.transmitted.duration
check(Math.abs(width.amplitude_fs2-.25/sigma**2)<1e-9)
check(Math.abs(width.phase_fs2-(chirp*sigma)**2)<1e-9)
query.amplitudes[0]=[0,0]
check(pulse(query).centroid.transmitted.duration.status==="unresolved")
