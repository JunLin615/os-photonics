"use strict"
const run=require("../os_photonics/phasefit.cjs")
const q={"task":"phasefit","source":"synthetic","stationary":true,"cross_limit_W":1e-9,"offset_drift":{"source":"calibration","clock":"exposure","range_W_s":[0,5e-10]},"frames":[{"time_s":0,"phase_rad":0,"balanced_W":1.3e-9,"saturated":false,"error_W":1e-12,"phase_error_rad":0},{"time_s":1,"phase_rad":1.5707963267948966,"balanced_W":9.000000000000001e-10,"saturated":false,"error_W":1e-12,"phase_error_rad":0},{"time_s":2,"phase_rad":3.141592653589793,"balanced_W":-2.9999999999999995e-10,"saturated":false,"error_W":1e-12,"phase_error_rad":0},{"time_s":3,"phase_rad":0,"balanced_W":2.5e-9,"saturated":false,"error_W":1e-12,"phase_error_rad":0}]}
function good(test){if(!test)throw Error("phase offset drift")}
const at=z=>z.phase_rad[0]<Math.atan(1/3)&&z.phase_rad[1]>Math.atan(1/3)
const three={...q,frames:q.frames.slice(0,3)}
good(at(run(three))&&!at(run({...three,offset_drift:undefined})))
good(run({...q,offset_drift:undefined}).reason==="inconsistent_frames")
for(const shift of [-5,0,1e6]){
  const fit=run({...q,frames:q.frames.map(f=>({...f,time_s:f.time_s+shift})).reverse()})
  good(at(fit)&&fit.phase_rad[1]-fit.phase_rad[0]<.0031)
}
// Three identical commands cannot follow a common slope even though
// each pair separately permits one.
const altered=q.frames.concat({...q.frames[0],time_s:1,balanced_W:1.55e-9})
good(run({...q,frames:altered}).reason==="inconsistent_frames")
for(let j=0;j<=10;j++){
  const m=(j-5)*1e-10
  const frames=q.frames.map(f=>({...f,balanced_W:f.balanced_W+(m-4e-10)*f.time_s}))
  const fit=run({...q,frames,offset_drift:{...q.offset_drift,range_W_s:[-5e-10,5e-10]}})
  good(at(fit))
}
