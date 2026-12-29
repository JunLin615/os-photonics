"use strict";
const run=require("../os_photonics/pixelcal.cjs");
const detector=require("../os_photonics/detector.cjs");
const check=x=>{ if (!x) throw Error("pixel calibration assertion failed"); };
function near(x,y,tol=1e-12) {
  if (!Number.isFinite(x)||Math.abs(x-y)>tol) throw Error(x+" vs "+y);
}
const both=v=>[[v,v]];
// Uniform PSF over two pitch cells. Active rectangles occupy half each cell.
const prediction={task:"detector",source:"uniform",shape:[1,2],center_m:[0,0],
  pitch_m:[2,1],active_m:[1,1],power_W:16,
  psf:{x_m:[-2,2],y_m:[-.5,.5],psf_per_m2:[[.25,.25],[.25,.25]]}};
const calibration={source:"generated",kind:"synthetic",instrument:"ideal",
  dark_id:"dark",flat_id:"flat",wavelength_nm:532,exposure_s:.01,
  flat_W_m2:10,flat_sigma_W_m2:2,dark_DN:both(10),dark_sigma_DN:both(3),
  flat_DN:both(110),flat_sigma_DN:both(4),electrons_per_DN:both(2),
  read_sigma_DN:both(1),saturation_DN:both(255)};
const fit={id:"a",split:"fit",raw_DN:both(50),source:"generated",kind:"synthetic"};
const holdout={...fit,id:"b",split:"holdout",raw_DN:both(60)};
const base={prediction,calibration,observations:[fit,holdout]};
const out=run(base);
check(out.x_m.join(",")==="-1,1"&&out.y_m[0]===0);
near(out.frames[0].active_W,8);
near(out.frames[0].chi2,0);
const h=out.frames[1], p=h.pixels[0][0];
near(p.irradiance_W_m2,5);
near(p.power_W,5);
near(p.residual_W,1);
// Var_ind = 0.1² [1+25+(.5*3)²+(.5*4)²]. Common loading = 1 W.
// In the symmetric direction the covariance eigenvalue is var_ind + 2.
const variance=.3225;
near(p.independent_sigma_W**2,variance);
near(p.sigma_W**2,variance+1);
near(h.active_sigma_W**2,2*variance+4);
near(h.chi2,2/(variance+2));
near(out.calibration.pixels[0][0].predicted_DN,50);
const changed=run({...base,prediction:detector(prediction),
  observations:[fit,{...holdout,raw_DN:[[255,null]]}]});
check(JSON.stringify(changed.frames[0])===JSON.stringify(out.frames[0]));
check(changed.frames[1].active_W===null&&changed.frames[1].chi2===null);
check(changed.frames[1].pixels[0][0].flags.includes("saturated"));
check(changed.frames[1].pixels[0][1].flags.includes("missing_reading"));

// Negative dark-subtracted readings remain signed. Unequal pixel responses
// do not require a global flat renormalization.
const varied=run({...base,calibration:{...calibration,flat_DN:[[110,210]]},
  observations:[{...fit,raw_DN:[[0,90]]}]}).frames[0];
near(varied.pixels[0][0].power_W,-1);
near(varied.pixels[0][1].power_W,4);
const cropped={...prediction,psf:{...prediction.psf,x_m:[-1,2]}};
const partial=run({...base,prediction:cropped}).frames[0];
check(partial.pixels[0][0].flags.includes("uncovered"));
check(partial.active_W===null&&partial.usable_count===1);
near(partial.usable_power_W,4);
const bad=run({...base,calibration:{...calibration,flat_DN:[[10,255]]}});
check(bad.frames[0].pixels[0][0].flags.includes("nonpositive_flat"));
check(bad.frames[0].pixels[0][1].flags.includes("saturated_calibration"));
for (const change of [{observations:[fit,{...holdout,id:"a"}]},
    {observations:[{...holdout,id:"flat"}]},{observations:[{...fit,exposure_s:.02}]},
    {calibration:{...calibration,center_m:[1,0]}},
    {calibration:{...calibration,read_sigma_DN:[[1]]}}]) {
  let rejected=false;
  try { run({...base,...change}); } catch { rejected=true; }
  check(rejected);
}
