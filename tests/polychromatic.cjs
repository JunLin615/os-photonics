"use strict";
const run=require("../os_photonics/polychromatic.cjs");
function near(x,y) {
  if (!Number.isFinite(x) || Math.abs(x-y)>1e-11) throw Error(x+" != "+y);
}
function check(x) { if (!x) throw Error("polychromatic check failed"); }
function fails(req) {
  try { run(req); } catch { return; }
  throw Error("accepted bad input");
}
const zero=[0,0,0,0,0];
const blue={source:"blue",wavelength_nm:450,power_W:1,psf_per_m2:[zero,[0,1,0,0,0],zero]};
const red={source:"red",wavelength_nm:650,power_W:1,psf_per_m2:[zero,[0,0,0,1,0],zero]};
const base={source:"synthetic",x_m:[-2,-1,0,1,2],y_m:[-1,0,1],lines:[blue,red],
  frequencies_per_m:[[0,0],[.25,0],[.6,0]],detector:{shape:[1,2],center_m:[0,0],pitch_m:[2,2]}};
// Sampled transforms of displaced unit masses have phases +pi/2 and -pi/2.
const out=run(base);
near(out.otf.samples[0].mtf,1);
near(out.otf.samples[1].mtf,0);
check(out.otf.samples[1].phase_rad===null&&out.otf.samples[2].beyond_step_limit);
near(out.detector.pixel_W[0][0],1);
near(out.detector.pixel_W[0][1],1);
near(out.psf.diagnostics.window_balance_error_W,0);
check(out.psf.diagnostics.focal_undersampling===null);

// The red window contains only half its full-plane power. Its contribution
// to the sampled transform is 3*0.5 W, without separate renormalization.
const cropped={...red,power_W:3,psf_per_m2:[zero,[0,0,0,.5,0],zero]};
const unequal=run({...base,lines:[blue,cropped]});
near(unequal.psf.peak_xy_m[0],1);
near(unequal.psf.window_fraction,.625);
near(unequal.lines[1].remaining_W,1.5);
near(unequal.detector.active_W,2.5);
near(unequal.detector.remaining_W,1.5);
near(unequal.otf.samples[1].otf[1],-.2);
near(unequal.otf.samples[1].otf[0],0);

// Two small pupil patches with differential OPD d*X/f shift each
// monochromatic fringe maximum to X, independent of wavelength.
const patch={points_m:[[0,0,0],[.001,0,0]],center_m:[0,0,0],
  focal_length_m:.1,area_m2:[1e-9,1e-9]};
function line(wavelength_nm,shift) {
  return {source:"tilted",wavelength_nm,power_W:1,
    pupil:{...patch,opd_m:[0,.001*shift/.1]}};
}
const tilted=run({source:"chromatic",lines:[line(500,-1e-5),line(600,1e-5)],
  x_m:[-1e-5,0,1e-5],y_m:[-1e-5,0,1e-5]});
near(tilted.lines[0].peak_xy_m[0],-1e-5);
near(tilted.lines[1].peak_xy_m[0],1e-5);
check(tilted.psf.diagnostics.focal_undersampling===false);
fails({...base,lines:[blue,{...red,x_m:[-2,-1,0,1,3]}]});
fails({...base,lines:[{...blue,power_W:-1}]});
fails({...base,lines:[{...red,psf_per_m2:[zero,[0,0,null,1,0],zero]}]});
fails({...base,lines:[{...red,pupil:patch}]});
