'use strict';
const retrieve=require('../os_photonics/retrieval.cjs');
const waves=require('../os_photonics/waves.cjs');
const base={source:'synthetic',wavelength_nm:600,dx_nm:500,dy_nm:500};
function near(a,b,tol=1e-11) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((v,i)=>near(a[i],v,tol));
  } else if (!Number.isFinite(a) || Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('retrieval assertion failed'); }

// Independent analytic two-pixel example. DC and the Nyquist bin have
// longitudinal wavenumbers k and 0.8k. The intensity contrast depends
// only on sin(delta), so two relative phases give identical predictions.
const delta=0.36;
function plane(z_nm,role) {
  const contrast=Math.sin(delta)*Math.sin(2*Math.PI*z_nm*0.2/600);
  return {role,z_nm,intensity:[[1+contrast,1-contrast]]};
}
const example={...base,planes:[plane(0,'fit'),plane(750,'fit'),plane(300,'holdout')]};
const one=retrieve(example);
near(one.phase_rad,[[0,-delta]]);
near(one.gauge_pixel_yx,[0,0]);
near(one.predictions[2].relative_l2,0);
const other=retrieve({...example,initial_phase_rad:[[0.7,0.7+delta-Math.PI]]});
near(other.phase_rad,[[0,delta-Math.PI]]);
near(other.predictions[2].relative_l2,0);
check(other.iterations===0 && other.status==='fit_tolerance_met');
const stopped=retrieve({...example,max_iterations:0});
check(stopped.status==='iteration_limit' && stopped.history.length===1);

// Corrupt only the holdout. Fit trajectory and field must stay unchanged.
const dirty=retrieve({...example,planes:[...example.planes.slice(0,2),
  {z_nm:300,role:'holdout',intensity:[[0,0]]}]});
near(dirty.history,one.history,0);
near(dirty.field,one.field,0);
check(dirty.predictions[2].relative_l2===null && dirty.predictions[2].rmse>1);

// Synthetic round trip for a nonsquare complex grid with multiple fit distances.
const field=[[[1,0],[0.8,0.1],[0.9,-0.3]],[[0.6,0.1],[0.8,-0.1],[0.7,0.4]]];
const planes=[0,350,760,1180,950].map((z_nm,i)=>({
  role:i===4?'holdout':'fit',z_nm,
  intensity:waves({...base,field,z_nm}).field.map(row=>row.map(([a,b])=>a*a+b*b))
}));
const fit=retrieve({...base,planes,tolerance:1e-9,max_iterations:100});
check(fit.fit_relative_l2<1e-9 && fit.predictions[4].relative_l2<2e-9);
near(fit.field,field,1e-8);
near(fit.fit_relative_l2,Math.min(...fit.history));
const darkPixel=retrieve({...example,max_iterations:0,
  planes:[{z_nm:0,role:'fit',intensity:[[0,1]]},example.planes[1]]});
check(darkPixel.phase_rad[0][0]===null);
near(darkPixel.gauge_pixel_yx,[0,1]);
for (const invalid of [{planes:[example.planes[0]]},{source:''},{max_iterations:-1},
  {planes:[...example.planes,plane(750,'holdout')]},{initial_phase_rad:[[0,NaN]]},
  {planes:[example.planes[0],{role:'fit',z_nm:75,intensity:[[-1,0]]}]}]) {
  let threw=false;
  try { retrieve({...example,...invalid}); } catch { threw=true; }
  check(threw);
}
