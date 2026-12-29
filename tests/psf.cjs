'use strict';
const psf=require('../os_photonics/psf.cjs');
const wavefront=require('../os_photonics/wavefront.cjs');
function near(a,b,tol=1e-11) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((x,i)=>near(a[i],x,tol));
  } else if (!Number.isFinite(a)||Math.abs(a-b)>tol*Math.max(1,Math.abs(b)))
    throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('PSF assertion failed'); }
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const base={frame:'bench',source:'synthetic',center_m:[0,0,0],wavelength_nm:500,
  focal_length_m:0.1,x_m:[0],y_m:[0]};
const lambda=500e-9, D=1e-3, step=lambda*base.focal_length_m/D;
function slit(n) {
  return psf({...base,points_m:array(n,i=>[((i+0.5)/n-0.5)*D,0,0]),
    area_m2:array(n,()=>D*D/n),opd_m:array(n,()=>0),x_m:[0,step/2,step]});
}
// Continuous slit first null and half-fringe sinc² limit.
const coarse=slit(8), fine=slit(64);
const error=s=>Math.abs(s.psf_per_m2[0][1]/s.ideal_peak_per_m2-4/Math.PI**2);
check(error(fine)<error(coarse)/60 && error(fine)<1e-4);
near(fine.ideal_peak_per_m2,4e8);
near(fine.psf_per_m2[0][2]/fine.ideal_peak_per_m2,0);
near(fine.axial_strehl,1);

// A phase ramp moves the peak by f times OPD slope divided by n.
// Nonuniform areas and weights distinguish field sums from power sums.
const points_m=[[-D/4,0,0],[D/4,0,0],[0,D/4,0]];
const pupil={...base,n:1.5,points_m,area_m2:[1e-7,2e-7,3e-7],amplitude:[2,1,0],
  opd_m:[-lambda/4,lambda/4,null],x_m:[0,step/1.5,2*step/1.5]};
const tilt=psf(pupil);
near(tilt.axial_strehl,0);
near(tilt.sampled_strehl,1);
near(tilt.peak_xy_m,[step/1.5,0]);
near(tilt.ideal_peak_per_m2,(4e-7)**2/(6e-7*(lambda*0.1/1.5)**2));
check(!tilt.missing_indices.length && tilt.window_fraction===null);
const piston=psf({...pupil,opd_m:[lambda/4,lambda/4,null]});
near(piston.field_per_m[0][0][1],Math.sqrt(piston.ideal_peak_per_m2));
const partial=psf({...pupil,amplitude:[1,1,1]});
near(partial.coverage,0.5);
check(partial.status==='partial_pupil' && partial.missing_indices[0]===2);

// Discrete Parseval over one full Fourier period. Duplicated boundary
// values have half weight in the trapezoidal rule on each axis.
const mesh=array(4,j=>array(6,i=>[i*D/6,j*D/4,0])).flat();
const periodic={...base,points_m:mesh,area_m2:mesh.map(()=>D*D/24),
  opd_m:mesh.map((_,i)=>lambda*Math.sin(i)),amplitude:mesh.map((_,i)=>i+1),
  x_m:array(7,i=>step*(i-3)),y_m:array(5,j=>step*(j-2))};
const result=psf(periodic);
near(result.window_fraction,1);
check(result.diagnostics.focal_undersampling);

// Independent reflected-wavefront phasor sum on irregular areas.
const reference=wavefront({...base,points_m,area_m2:pupil.area_m2,
  displacement_m:[[0,0,0],[0,0,45e-9],[0,0,-80e-9]]});
const irregular=psf({...base,points_m,area_m2:pupil.area_m2,opd_m:reference.opd_m});
near(irregular.axial_strehl,reference.piston_removed.relative_axial_intensity);
for (const invalid of [{opd_m:[null,null,null]},{x_m:[0,0]},{amplitude:[-1,1,1]},
    {mask:[false,false,false]},{focal_length_m:0}]) {
  let threw=false;
  try { psf({...pupil,...invalid}); } catch { threw=true; }
  check(threw);
}
