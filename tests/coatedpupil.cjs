'use strict';
const solve=require('../os_photonics/coatedpupil.cjs');
const film=require('../os_photonics/film.cjs');
const psf=require('../os_photonics/psf.cjs');
function near(a,b,tol=1e-11) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((v,i)=>near(a[i],v,tol));
  } else if (!Number.isFinite(a)||Math.abs(a-b)>tol*Math.max(1,Math.abs(b)))
    throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('coated pupil assertion failed'); }
const stack={substrate_n:1.5,layers:[{n:1}]};
const base={source:'synthetic',frame:'bench',stack,thickness_nm:[[0],[150]],
  angle_deg:0,polarization:'s',wavelength_nm:600,
  points_m:[[-0.00025,0,0],[0.00025,0,0]],center_m:[0,0,0],opd_m:[0,0],
  area_m2:[1e-7,1e-7],power_W:1,focal_length_m:0.1,x_m:[0,60e-6],y_m:[0]};

// A matched spacer adds 2 k0 d on reflection. A quarter wave reverses
// the amplitude without altering power. A half-wave OPD reverses it back.
const dark=solve(base);
near(dark.samples.map(r=>r.r),[[-0.2,0],[0.2,0]]);
near(dark.reflected_W,0.04);
near(dark.psf.axial_strehl,0);
near(dark.psf.sampled_strehl,1);
near(dark.psf.peak_xy_m,[60e-6,0]);
const bright=solve({...base,opd_m:[0,300e-9]});
near(bright.psf.axial_strehl,1);
near(bright.irradiance_W_m2[0][0],0.04*2e-7/(600e-9*0.1)**2);

// An oblique spacer's round-trip phase uses n cos(theta).
for (const polarization of ['s','p']) {
  const tilted=solve({...base,polarization,angle_deg:60,thickness_nm:[[0],[300]]});
  near(tilted.psf.axial_strehl,0);
  near(tilted.reflected_W,film({...base,polarization,angle_deg:60,substrate_n:1.5,layers:[]}).R);
}

// Nonuniform power weights are area times amplitude squared. A uniform
// coating leaves the normalized PSF unchanged under either polarization.
const lossy={...base,stack:{substrate_n:1.5,layers:[{n:[2,0.3]}]},
  thickness_nm:[[80],[80]],amplitude:[2,1],area_m2:[1e-7,2e-7],angle_deg:45};
for (const polarization of ['s','p']) {
  const out=solve({...lossy,polarization});
  near(out.samples.map(r=>r.incident_W),[2/3,1/3]);
  near(out.psf.psf_per_m2,psf(lossy).psf_per_m2);
  near(out.absorbed_W,out.covered_layer_absorbed_W[0]);
  near(out.balance_error_W,0);
  check(out.absorbed_W>0.1);
}
const partial=solve({...base,opd_m:[0,null]});
near(partial.missing_phase_W,0.02);
near(partial.psf_power_W,0.02);
near(partial.reflected_W,0.04);
near(partial.psf.coverage,0.5);
near(partial.psf.missing_indices,[1]);
const unknown=solve({...base,thickness_nm:[null,[150]]});
check(unknown.reflected_W===null&&unknown.psf.status==='partial_pupil');
near(unknown.unknown_incident_W,0.5);
near(unknown.balance_error_W,0);
const clear=solve({...base,stack:{substrate_n:1,layers:[{n:1}]}});
check(clear.psf===null&&clear.irradiance_W_m2===null&&clear.status==='no_resolved_field');
for (const invalid of [{thickness_nm:[[],[]]},{thickness_nm:[[-1],[1]]},
    {mask:[false,false]},{polarization:'unpolarized'},{power_W:-1}]) {
  let threw=false;
  try { solve({...base,...invalid}); } catch { threw=true; }
  check(threw);
}
