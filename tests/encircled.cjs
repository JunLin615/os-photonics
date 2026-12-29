'use strict';
const solve=require('../os_photonics/encircled.cjs');
const psf=require('../os_photonics/psf.cjs');
const source='synthetic';
function near(a,b,tol=1e-11) {
  if (!Number.isFinite(a)||Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('encircled assertion failed'); }
const base={source,center_m:[0,0],radii_m:[0,0.5,1,2],power_W:4,
  psf:{x_m:[-1,1],y_m:[-1,1],psf_per_m2:[[0.25,0.25],[0.25,0.25]]}};
const disk=solve(base);
near(disk.samples[0].covered_fraction,0);
near(disk.samples[1].covered_fraction,Math.PI/16);
near(disk.samples[2].covered_W,Math.PI);
near(disk.samples[3].outside_window_m2,4*Math.PI-4);
near(disk.samples[3].fraction_bounds[1],1);

// Radius 1 at x=0.5 extends beyond x=1 by a circular cap of height 0.5.
const cap=solve({...base,center_m:[0.5,0],psf:{...base.psf,
  psf_per_m2:[[0.125,0.125],[0.125,0.125]]}}).samples[2];
const lost=Math.PI/3-Math.sqrt(3)/4;
near(cap.outside_window_m2,lost);
near(cap.covered_fraction,(Math.PI-lost)/8);
near(cap.fraction_bounds[1],cap.covered_fraction+0.5);
check(!cap.complete);

// For bilinear 4xy the average over a centered disk equals the value
// at its center. Quarter disk at the origin integrates to r^4/2.
const x=[0,0.2,0.7,1],y=[0,0.4,1];
const ramp={source,center_m:[0.4,0.6],radii_m:[0.3],
  psf:{x_m:x,y_m:y,psf_per_m2:y.map(v=>x.map(u=>4*u*v))}};
const smooth=solve(ramp).samples[0];
near(smooth.covered_fraction,Math.PI*0.3**2*4*0.4*0.6);
near(smooth.coverage,1);
check(smooth.complete);
const quarter=solve({...ramp,center_m:[0,0]}).samples[0];
near(quarter.covered_fraction,0.3**4/2);
near(quarter.coverage,0.25);

// A null corner excludes exactly one of four equal cells.
const missing=solve({...base,psf:{x_m:[-1,0,1],y_m:[-1,0,1],
  psf_per_m2:[[null,0.25,0.25],[0.25,0.25,0.25],[0.25,0.25,0.25]]}});
near(missing.window_integral,0.75);
near(missing.samples[2].missing_area_m2,Math.PI/4);
near(missing.samples[2].coverage,0.75);
near(missing.samples[2].covered_fraction,3*Math.PI/16);
near(missing.samples[2].fraction_bounds[1],3*Math.PI/16+0.25);
check(missing.status==='partial');
const over=solve({...base,psf:{...base.psf,psf_per_m2:[[1,1],[1,1]]}});
check(over.status==='excess_integral'&&over.samples[1].fraction_bounds===null);
near(over.remaining_fraction,-3);

const image=psf({source,frame:'bench',center_m:[0,0,0],points_m:[[-1e-4,0,0],[1e-4,0,0]],
  wavelength_nm:500,focal_length_m:0.1,opd_m:[0,0],area_m2:[2e-7,2e-7],
  x_m:[-1e-5,0,1e-5],y_m:[-1e-5,0,1e-5]});
const integrated=solve({...base,psf:image,radii_m:[2e-5]});
near(integrated.samples[0].covered_fraction,image.window_fraction);
near(integrated.diagnostics.supplied_window_difference,0);
for (const invalid of [{radii_m:[0.3,0.2]},{power_W:-1},{center_m:[1]},
    {psf:{...base.psf,x_m:[0,0]}}]) {
  let threw=false;
  try { solve({...base,...invalid}); } catch { threw=true; }
  check(threw);
}
