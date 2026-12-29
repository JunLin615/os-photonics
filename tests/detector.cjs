'use strict';
const detector=require('../os_photonics/detector.cjs');
const psf=require('../os_photonics/psf.cjs');
const source='synthetic';
function near(a,b,tol=1e-11) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((v,i)=>near(a[i],v,tol));
  } else if (!Number.isFinite(a)||Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('detector assertion failed'); }
const base={source,power_W:2,center_m:[0.0005,0.0005],shape:[1,2],
  pitch_m:[0.0005,0.001],active_m:[0.0004,0.001],
  psf:{x_m:[0,0.001],y_m:[0,0.001],psf_per_m2:[[1e6,1e6],[1e6,1e6]]}};
const flat=detector(base);
near(flat.pixel_W,[[0.8,0.8]]);
near(flat.gap_W,0.4);
near(flat.outside_fov_bounds_W,[0,0]);

// Exact integral of 4xy over each pixel on an uneven input grid.
const x=[0,0.2,0.7,1],y=[0,0.3,1];
const ramp={source,power_W:16,center_m:[0.5,0.5],shape:[2,2],pitch_m:[0.5,0.5],
  psf:{x_m:x,y_m:y,psf_per_m2:y.map(v=>x.map(u=>4*u*v))}};
const full=detector(ramp);
near(full.pixel_W,[[1,3],[3,9]]);
near(full.diagnostics.coarsening.pixel_l1_W,0);
const crop=detector({...ramp,shape:[1,1],center_m:[0.5,0.25],active_m:[0.25,0.5]});
near(crop.active_W,1);
near(crop.gap_W,1);
near(crop.covered_outside_fov_W,14);
near(crop.outside_fov_bounds_W,[14,14]);

// Half of the physical power lies outside the supplied PSF window.
// A larger detector leaves that power unassigned, not automatically lost.
const faint={...base,psf:{...base.psf,psf_per_m2:[[5e5,5e5],[5e5,5e5]]}};
const small=detector(faint);
near(small.outside_fov_bounds_W,[1,1]);
const large=detector({...faint,shape:[1,4]});
near(large.fov_coverage,0.5);
near(large.uncovered_fov_m2,1e-6,1e-18);
near(large.active_bounds_W,[0.8,1.8]);
near(large.outside_fov_bounds_W,[0,1]);
check(large.pixel_W[0][0]===null&&large.active_W===null&&large.status==='partial');

const missing=detector({...ramp,psf:{...ramp.psf,
  psf_per_m2:ramp.psf.psf_per_m2.map((row,j)=>row.map((v,i)=>i||j?v:null))}});
near(missing.fov_coverage,0.94);
near(missing.remaining_W,16*(0.2*0.3)**2);
check(missing.pixel_W[0][0]===null&&missing.diagnostics.coarsening===null);
const excess=detector({...base,psf:{...base.psf,psf_per_m2:[[2e6,2e6],[2e6,2e6]]}});
check(excess.outside_fov_bounds_W===null&&excess.status==='excess_integral');
near(excess.remaining_W,-2);

// Compare total covered watts to the independent PSF output integral.
const input=psf({frame:'bench',source,points_m:[[-0.00025,0,0],[0.00025,0,0]],
  center_m:[0,0,0],wavelength_nm:500,focal_length_m:0.1,
  opd_m:[0,0],area_m2:[1e-7,1e-7],x_m:[-25e-6,0,25e-6],y_m:[-25e-6,0,25e-6]});
const image=detector({source,psf:input,power_W:3,center_m:[0,0],shape:[2,2],pitch_m:[25e-6,25e-6]});
near(image.active_W,3*input.window_fraction);
check(image.diagnostics.coarsening.pixel_l1_W>0);

for (const invalid of [{power_W:-1},{pitch_m:[0,1]},{shape:[1.5,2]},{active_m:[1,1]},
    {psf:{...base.psf,x_m:[0,0]}}]) {
  let threw=false;
  try { detector({...base,...invalid}); } catch { threw=true; }
  check(threw);
}
