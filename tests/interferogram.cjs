"use strict";
const run=require("../os_photonics/interferogram.cjs");
const check=ok=>{ if (!ok) throw Error("interferogram check failed"); };
function near(x,y,tol=1e-12) {
  if (!(Math.abs(x-y)<=tol)) throw Error(x+" != "+y);
}
const pi=Math.PI,zero=[0,0],X=[[1,0],zero],Y=[zero,[1,0]];
const detector={shape:[1,1],center_m:[0,0],pitch_m:[1,1]};
const image={task:"sampled",source:"analytic",wavelength_nm:500,detector,
  x_m:[-.5,.5],y_m:[-.5,.5],field_sqrt_W_per_m:[[X,X],[X,X]]};
const reference={source:"analytic",field_sqrt_W_per_m:X,frequency_per_m:[0,0]};
const base={image,reference,phase_rad:[0,pi/2,pi,3*pi/2]};
const equal=run(base);
[4,2,0,2].forEach((w,j)=>near(equal.frames[j].active_W,w));
near(equal.pixels[0][0].visibility,1);
const orthogonal=run({...base,reference:{...reference,field_sqrt_W_per_m:Y}});
orthogonal.frames.forEach(frame=>near(frame.active_W,2));
const projected=run({...base,image:{...image,analyzer:Y}});
projected.frames.forEach(frame=>near(frame.active_W,0));

// Rectangular integral of a tilted plane wave. A whole fringe inside a
// pixel cancels even though the two sampled endpoints have identical phase.
const tilt=f=>run({...base,reference:{...reference,frequency_per_m:f}});
check(tilt([1,0]).pixels[0][0].peak_phase_rad===null);
tilt([1,0]).frames.forEach(frame=>near(frame.active_W,2));
near(tilt([.5,.5]).pixels[0][0].cross_W[0],4/(pi*pi));
const small=tilt([1e-9,0]);
near(small.frames[0].active_W,4);

// Signal E_x=x. The reference is exp(i 2πx), giving -i/(2π) for
// the integrated cross term over [-1/2,1/2]. Check phase sign.
const ramp=[[[-.5,0],zero],[[.5,0],zero]];
const linear=run({...base,image:{...image,field_sqrt_W_per_m:[ramp,ramp]},
  reference:{...reference,frequency_per_m:[1,0]}});
near(linear.pixels[0][0].signal_W,1/12);
near(linear.pixels[0][0].cross_W[1],-1/(2*pi));
near(linear.frames[1].active_W,1+1/12-1/pi);
const partial=run({...base,image:{...image,detector:{...detector,center_m:[.25,0]}}});
check(partial.status==="partial" && partial.frames[0].active_W===null);
near(partial.pixels[0][0].coverage,.75);
near(partial.frames[0].covered_active_W,3);

// End-to-end dipole with a real incident field and complex radiation phase.
const sample={task:"scatterimage",source:"synthetic",irradiance_W_m2:1e6,
  device:{task:"voxeliter",wavelength_nm:532,pitch_nm:20,cells:[{ijk:[0,0,0],n:1.5}]},
  na:.8,magnification:20,axis:[0,0,1],x_axis:[1,0,0],
  x_m:[-1e-6,0,1e-6],y_m:[-1e-6,0,1e-6],
  detector:{...detector,pitch_m:[2e-6,2e-6]}};
const dipole=run({...base,image:sample,reference:{...reference,field_sqrt_W_per_m:[[.01,0],zero]}});
const frames=dipole.frames.map(f=>f.active_W);
const pixel=dipole.pixels[0][0];
near((frames[0]-frames[2])/(4*pixel.cross_W[0]),1);
near((frames[1]-frames[3])/(4*pixel.cross_W[1]),1,1e-9);
near(pixel.reference_W/1e-16,4);
check(pixel.visibility>.9 && pixel.visibility<1 && dipole.diagnostics.coarsening.cross_l1_W>0);
for (const bad of [{phase_rad:[]},{reference:{...reference,frequency_per_m:[3e6,0]}},
  {image:{...image,field_sqrt_W_per_m:[[X],[X]]}}]) {
  let rejected=false;
  try { run({...base,...bad}); } catch { rejected=true; }
  check(rejected);
}
