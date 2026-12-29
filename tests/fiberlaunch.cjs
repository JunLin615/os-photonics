'use strict';
const fiberlaunch = require('../os_photonics/fiberlaunch.cjs');
const fiber = require('../os_photonics/fiber.cjs');
const psf = require('../os_photonics/psf.cjs');
function check(ok) { if (!ok) throw Error('failed fiber launch check'); }
function near(x,y,tol=1e-12) { if (!(Math.abs(x-y)<tol)) throw Error(x+' vs '+y); }

const base = {wavelength_nm:1550,n_core:1.45,n_clad:1.444,radius_nm:4100,
  phase_reference:'plane'};
const w = 5e-6;
function gaussian(axis) {
  return {source:'synthetic Gaussian',frame:'bench',x_m:axis,y_m:axis,
    field_per_m:axis.map(y => axis.map(x =>
      [0,Math.sqrt(2/Math.PI)/w*Math.exp(-(x*x+y*y)/(w*w))]))};
}
function grid(size) {
  return Array.from({length:2*size+1},(_,i) => (i-size)*0.25e-6);
}
const large = fiberlaunch({...base,focal:gaussian(grid(60))});
const small = fiberlaunch({...base,focal:gaussian(grid(22))});
const analytic = fiber({...base,waist_nm:5000});
near(large.window_amplitude[0],0);
near(large.window_amplitude[1],analytic.gaussian_amplitude[0],2e-6);
check(large.diagnostics.mesh_delta_exceeds_tail);
near(large.field_window_fraction,1,1e-8);
check(small.full_fraction_interval[0]<analytic.gaussian_power_fraction &&
      small.full_fraction_interval[1]>analytic.gaussian_power_fraction);
check(small.unknown_amplitude_bound>0.01);

// Opposite signs at equal radii cancel. Relative to the bench origin,
// a quarter turn at x = +h gives a purely imaginary, constructive result.
const h=2e-6, q=1e5;
const odd = {source:'synthetic odd',frame:'bench',x_m:[-h,h],y_m:[-h,h],
  field_per_m:[[[-q,0],[q,0]],[[-q,0],[q,0]]]};
const zero = fiberlaunch({...base,focal:odd});
near(zero.window_coupled_fraction,0);
near(zero.field_window_fraction,4*h*h*q*q);
const tilted = fiberlaunch({...base,focal:odd,tilt_xy:[1550e-9/(4*h),0]});
near(tilted.window_amplitude[1],Math.sqrt(zero.field_window_fraction*zero.mode_window_fraction));
const plus = fiberlaunch({...base,focal:odd,offset_m:[h,0]});
const minus = fiberlaunch({...base,focal:odd,offset_m:[-h,0]});
check(plus.window_amplitude[0]>0);
near(plus.window_amplitude[0],-minus.window_amplitude[0]);

// Independent PSF window integral on a nonuniform grid and a quarter
// cycle Fresnel phase on all four corners of a square.
const pupil = {source:'synthetic pupil',frame:'bench',points_m:[[0,0,0],[h,0,0]],
  center_m:[0,0,0],area_m2:[1e-12,1e-12],opd_m:[0,null],wavelength_nm:1550,
  focal_length_m:4*h*h/1550e-9,x_m:[-h,h],y_m:[-h,h]};
const focus = p => fiberlaunch({...base,focal:psf(p),phase_reference:'psf',
  focal_length_m:p.focal_length_m});
const restored = focus(pupil);
near(restored.window_amplitude[0],0);
near(restored.diagnostics.max_added_phase_step_cycles[0],0.5);
check(restored.window_amplitude[1]>0 && restored.pupil_status==='partial_pupil');
const irregular = {...pupil,x_m:[-h,-h/3,h],y_m:[-h,h/2,h]};
near(focus(irregular).field_window_fraction,psf(irregular).window_fraction);
const excess = fiberlaunch({...base,focal:{...odd,x_m:[-50*h,50*h]}});
check(excess.field_window_fraction>1 && excess.full_fraction_interval===null);
for (const bad of [{tilt_xy:[0,2]},{phase_reference:'psf'},{focal:{...odd,x_m:[h,h]}},
    {focal:{...odd,field_per_m:[[0,1],[1,0]]}},{focal:{...odd,wavelength_nm:1000}}]) {
  let failed = false;
  try { fiberlaunch({...base,focal:odd,...bad}); } catch { failed=true; }
  check(failed);
}

const stored = JSON.parse(JSON.stringify(psf({...pupil,n:1.33})));
const auto = {focal:stored,n_core:1.45,n_clad:1.444,radius_nm:4100};
const projected = fiberlaunch(auto);
near(projected.wavelength_nm,1550);
near(projected.n,1.33);
near(projected.window_amplitude[0]/projected.window_amplitude[1],
     1/Math.tan(1.33*Math.PI/2));
for (const change of [{phase_reference:"plane"},{wavelength_nm:1551},
    {focal_length_m:2*pupil.focal_length_m},{n:1}]) {
  let rejected=false;
  try { fiberlaunch({...auto,...change}); } catch { rejected=true; }
  check(rejected);
}
