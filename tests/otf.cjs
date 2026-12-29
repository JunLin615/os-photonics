'use strict';
const otf=require('../os_photonics/otf.cjs');
const psf=require('../os_photonics/psf.cjs');
const source='synthetic';
const pupil={field:[[[1,0]]],dx_m:0.001,dy_m:0.0005,wavelength_nm:500,focal_length_m:0.1};
const base={source,pupil,frequencies_per_m:[[0,0],[10000,0],[0,2500],[10000,2500],[20000,0]]};
function near(a,b,tol=1e-11) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((v,i)=>near(a[i],v,tol));
  } else if (!Number.isFinite(a)||Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('OTF assertion failed'); }
const rect=otf(base);
near(rect.samples.map(r=>r.mtf),[1,0.5,0.75,0.375,0]);
near(rect.diagnostics.support_bound_per_m,[20000,10000],1e-8);
check(rect.samples[4].phase_rad===null);

// Two equal adjacent cells differ by a quarter cycle. At one cell shift,
// only one cross term contributes. Half a cell mixes that term with DC.
const phased=otf({...base,pupil:{...pupil,field:[[[1,0],[0,1]]]},
  frequencies_per_m:[[20000,0],[-20000,0],[10000,0],[40000,0]]});
near(phased.samples.map(r=>r.otf),[[0,-0.5],[0,0.5],[0.5,-0.25],[0,0]]);
near(phased.samples[0].phase_rad,-Math.PI/2);

// Fourier transform a shifted continuous rectangular-pupil sinc² PSF.
// Take a y-invariant section at fy=0. Enlarge the window independently.
const pitch=1/20000, shift=pitch/4;
function windowed(extent) {
  const x_m=Array.from({length:16*extent+1},(_,i)=>shift+(i/8-extent)*pitch);
  const row=x_m.map(x=>{
    const t=Math.PI*(x-shift)/pitch;
    return (t===0?1:(Math.sin(t)/t)**2)/pitch;
  });
  return otf({source,psf:{x_m,y_m:[0,1],psf_per_m2:[row,row]},
    frequencies_per_m:[[10000,0],[90000,0]]});
}
const coarse=windowed(8),fine=windowed(96);
const error=r=>Math.abs(r.samples[0].mtf-0.5);
check(error(fine)<error(coarse)/10 && error(fine)<0.001);
near(fine.samples[0].phase_rad,-Math.PI/4);
check(fine.samples[1].beyond_step_limit&&!fine.samples[0].beyond_step_limit);

// Nonuniform trapezoid weights and non-centered PSF location.
const point=otf({source,psf:{x_m:[0,0.25,1],y_m:[0,1,3],psf_per_m2:[
    [0,0,0],[0,4,0],[0,0,0]]},frequencies_per_m:[[1,0]]});
near(point.samples[0].otf,[0,-1]);
near(point.diagnostics.window_integral,3);
near(point.diagnostics.edge_weight_fraction,0);

// Consume a PSF result without changing its axes or centering.
const image=psf({frame:'bench',source,points_m:[[0,0,0]],center_m:[0,0,0],
  wavelength_nm:500,focal_length_m:0.1,opd_m:[0],area_m2:[1e-6],
  x_m:[0,1e-5],y_m:[0,1e-5]});
const integrated=otf({source,psf:image,frequencies_per_m:[[0,0],[50000,0]]});
near(integrated.diagnostics.window_integral,image.window_fraction);
near(integrated.samples.map(q=>q.mtf),[1,0]);

for (const invalid of [{pupil:{...pupil,field:[[[0,0]]]}},{psf:image},
    {frequencies_per_m:[[0,NaN]]},{phase_floor:-1},
    {pupil:undefined,psf:{...image,x_m:[0,0]}}]) {
  let threw=false;
  try { otf({...base,...invalid}); } catch { threw=true; }
  check(threw);
}
