"use strict"
const solve=require("../os_photonics/slitbound.cjs")
const q=require("../os_photonics/examples.cjs").slitbound
const check=x=>{if(!x)throw Error("slit response bound")}
const tri=q.readings[0]
const box={...tri,response:{source:"uniform",rows:[[530,1],[534,1]]}}
const U=solve(q).mean_T[1],b=solve({...q,readings:[box]}).mean_T[1]
check(U>=Math.SQRT1_2&&U<Math.SQRT1_2+1e-8&&Math.abs(b-.1)<1e-8)
check(solve({...q,readings:[tri,{...tri,id:"B",T:.3}]}).status==="inconsistent")
const same=solve({...q,target:tri.response,readings:[{...tri,T:.44,abs_error_T:.01}]})
check(Math.abs(same.mean_T[0]-.43)<1e-8&&Math.abs(same.mean_T[1]-.45)<1e-8)
// Affine T: symmetric kernels read their center value exactly.
const affine=w=>.45+.13*(w-532)
for(const center of [530.2,531,532,533.5]){
  const target={source:"tent",rows:[[center-.4,0],[center,1],[center+.4,0]]}
  const readings=[{...tri,T:.45},{...box,id:"B",T:.45},
    {...tri,id:"C",T:affine(531),response:{source:"tent",rows:[[530,0],[531,4],[532,0]]}}]
  const [l,h]=solve({...q,readings,target}).mean_T
  check(l<=affine(center)&&h>=affine(center))
}
for(const rows of [[[530,0],[531,0]],[[530,-1],[532,1]],[[533,1],[532,1]]]){
  let failed=false
  try{solve({...q,target:{source:"test",rows}})}catch{failed=true}
  check(failed)
}

const calibration={source:"synthetic response budget",offset_radius_nm:.004,unknown_fraction:.1}
function calibrated(c){
  return solve({...q,readings:[{...tri,response:{...tri.response,calibration:c}}]})
}
const actual=calibrated(calibration)
check(Math.abs(actual.calibration.readings[0].shift-.002)<1e-12)
check(Math.abs(actual.mean_T[1]-Math.sqrt(8*(.01/.9+.002))/.4)<1e-8)
// Shift the triangle right. The unknown tail sees no transmission.
// A passive step ending at .004 + sqrt(8*.01/.9) fits the observation.
const attainable=(.004+Math.sqrt(8*.01/.9))/.4
check(U<attainable&&attainable<=actual.mean_T[1])
check(calibrated({...calibration,unknown_fraction:1}).mean_T[1]===1)
const blur=solve({...q,target:{...q.target,calibration:{source:"synthetic",offset_radius_nm:.04}}})
check(Math.abs(blur.mean_T[1]-U-.1)<1e-10)
const zero=calibrated({source:"synthetic",tv:0})
check(Math.abs(zero.mean_T[1]-U)<1e-10)
for(const bad of [{tv:.02},{...calibration,unknown_fraction:1.1},{...calibration,offset_radius_nm:-1}]){
  let failed=false
  try{calibrated(bad)}catch{failed=true}
  check(failed)
}

const lobes={"source":"synthetic slit","kind":"synthetic","instrument":"ideal","specimen":"plate","angle_deg":45,"polarization":"s","target":{"source":"uniform signal","rows":[[530,0],[530.5,1],[531,0]]},"readings":[{"id":"a","T":0.2,"abs_error_T":0.001,"response":{"source":"mixed","rows":[[530,0],[530.5,1],[531,0],[532,0],[532.5,3],[533,0]]}},{"id":"b","T":0.25,"abs_error_T":0.001,"response":{"source":"side","rows":[[532,0],[532.5,1],[533,0]]}}]}
for(const readings of [lobes.readings,lobes.readings.slice().reverse()]){
  const [lo,hi]=solve({...lobes,readings}).mean_T
  check(Math.abs(lo-.043)<1e-8&&Math.abs(hi-.057)<1e-8)
}
lobes.readings[1].response.calibration={source:"line uncertainty",tv:.02}
const uncertain=solve(lobes)
check(uncertain.mean_T[0]===0&&Math.abs(uncertain.mean_T[1]-.117)<1e-8)
