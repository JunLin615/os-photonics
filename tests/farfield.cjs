'use strict';
const far = require('../os_photonics/farfield.cjs');
const fill = (h,w) => Array.from({length:h},()=>Array.from({length:w},()=>[1,0]));
const base = {wavelength_nm:500,dx_nm:250,dy_nm:200,field:fill(5,12),
  aperture:{shape:'rectangle',width_nm:2000,height_nm:600},
  directions:[[0,0],[0.125,0],[0.25,0],[0,-0.5]]};
function near(a,b,tol=1e-12) {
  if (!Number.isFinite(a) || Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('farfield assertion failed'); }

// Continuous 2000 x 600 nm aperture. First zero at sin(theta)=lambda/width.
const slit = far(base);
near(slit.samples[0].amplitude_nm2[0],1200000);
near(slit.samples[1].relative_intensity,4/Math.PI**2);
near(slit.samples[2].relative_intensity,0);
near(slit.samples[3].phi_deg,-90);
near(slit.samples[3].theta_deg,30);
near(slit.diagnostics.transmitted_fraction,0.4);
near(slit.diagnostics.edge_fraction,0);

// Positive x displacement adds negative phase under exp(-i omega t).
const shifted = far({...base,aperture:undefined,field:[[[0,0],[0,0],[1,0]]],
                     directions:[[0.5,0]]});
near(shifted.samples[0].amplitude_nm2[0],0,1e-9);
near(shifted.samples[0].amplitude_nm2[1],-50000*2*Math.sqrt(2)/Math.PI,1e-9);

// At radius 5000 nm a 100000 nm lens gives a quarter-cycle lag.
const lens = far({...base,field:fill(1,41),aperture:undefined,focal_length_nm:100000});
near(lens.pupil[0][40][1],-1);
near(lens.pupil[0][20][0],1);
check(!lens.diagnostics.lens_undersampled);
const fast = far({...base,dx_nm:1000,aperture:undefined,focal_length_nm:1000,
                  directions:[[0.4,0]]});
check(fast.diagnostics.lens_undersampled && fast.samples[0].beyond_nyquist);

// Convergence toward the exact area and first Airy zero of a 5 um disk.
function disk(count) {
  return far({...base,dx_nm:6000/count,dy_nm:6000/count,field:fill(count,count),
    aperture:{shape:'circle',diameter_nm:5000},
    directions:[[3.8317059702075123/(10*Math.PI),0]]});
}
const coarse = disk(20), fine = disk(96);
const error = d => Math.abs(d.diagnostics.open_area_nm2/(Math.PI*2500**2)-1);
check(error(fine)<error(coarse) && error(fine)<0.005);
check(fine.samples[0].relative_intensity<1e-5);
const dark = far({...base,field:[[[0,0]]]});
check(dark.samples[0].relative_intensity===null);
for (const invalid of [{directions:[[0.9,0.9]]},{aperture:{shape:'unknown'}},
                       {focal_length_nm:0},{field:[[[NaN,0]]]}]) {
  let threw = false;
  try { far({...base,...invalid}); } catch { threw=true; }
  check(threw);
}
