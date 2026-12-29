'use strict';
const solve=require('../os_photonics/polarpsf.cjs');
const oblique=require('../os_photonics/oblique.cjs');
const stokes=require('../os_photonics/stokes.cjs');
function near(a,b,tol=1e-10) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((v,i)=>near(a[i],v,tol));
  } else if (!Number.isFinite(a)||Math.abs(a-b)>tol*Math.max(1,Math.abs(b)))
    throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('polar PSF assertion failed'); }
const z=[0,0], x=[1,0], y=[0,1], I=[[x,z],[z,x]], flip=[[x,z],[z,[-1,0]]];
const base={frame:'bench',source:'synthetic',wavelength_nm:500,angle_deg:0,port:'reflection',
  points_m:[[-0.00025,0,0],[0.00025,0,0]],center_m:[0,0,0],area_m2:[1e-7,1e-7],
  opd_m:[0,0],jones:[I,I],stokes_W:[1,0,0,0],focal_length_m:0.1,
  x_m:[0,50e-6],y_m:[0],analyzer:[x,z]};
const peak=2e-7/(500e-9*0.1)**2;
const unpol=solve(base);
near(unpol.mode_powers_W,[0.5,0.5]);
near(unpol.stokes_W_m2[0][0],[peak,0,0,0]);
near(unpol.analyzer_W,0.5);
near(unpol.analyzer_W_m2[0][0],peak/2);

// Half-pupil y phase reversal redistributes two incoherent modes.
// The two focal points are linearly polarized on orthogonal axes.
const split=solve({...base,jones:[I,flip]});
near(split.stokes_W_m2[0][0],[peak/2,peak/2,0,0]);
near(split.stokes_W_m2[0][1],[peak/2,-peak/2,0,0]);

// Orthogonal x,y contributions from distinct points are coherent
// within one mode. Their relative +i phase extinguishes one analyzer.
const S=Math.SQRT1_2;
const circular=solve({...base,jones:[I,[[z,x],[y,z]]],stokes_W:[1,1,0,0],
  analyzer:[[S,0],[0,-S]]});
near(circular.stokes_W_m2[0][0].map(v=>v/peak),[0.5,0,0,-0.5]);
near(circular.analyzer_W_m2[0][0],0);
near(circular.analyzer_W,0.5);

// Uniform tilted uniaxial stack: compare to direct J C J† on each port.
const device={angle_deg:43,incident_n:1,substrate_n:1.52,wavelength_nm:500,
  layers:[{n_o:1.4,n_e:2.1,axis:[1,2,1],thickness_nm:115}],stokes_W:[2,0.3,-0.4,1.2]};
const coating=oblique(device), expected=stokes(device);
for (const port of ['reflection','transmission']) {
  const matrix=port==='reflection'?coating.r:coating.t;
  const n=port==='reflection'?1:device.substrate_n;
  const ref=port==='reflection'?expected.reflected_W:expected.transmitted_W;
  const out=solve({...base,...device,port,jones:[matrix,matrix]});
  near(out.output_W,ref[0]);
  near(out.stokes_W_m2[0][0].map(v=>v/(peak*n*n)),ref);
  near(out.analyzer_W,(ref[0]+ref[1])/2);
}

const blocked=solve({...base,mask:[true,false]});
near(blocked.blocked_W,0.5);
near(blocked.output_W,0.5);
near(blocked.stokes_W_m2[0][0][0],peak/4);
const partial=solve({...base,opd_m:[null,0]});
near(partial.missing_incident_W,0.5);
check(partial.output_W===null&&partial.status==='partial_pupil');
near(partial.covered_output_W,0.5);
const missing=solve({...base,jones:[null,null]});
check(missing.stokes_W_m2===null&&missing.status==='no_data');
const dark=solve({...base,mask:[false,false]});
near(dark.stokes_W_m2[0][0],[0,0,0,0]);
for (const invalid of [{analyzer:[x,y]},{stokes_W:[1,1,0,1]},
    {port:'transmission',incident_n:1.5,substrate_n:1,angle_deg:60},{jones:[I,[x,y]]}]) {
  let threw=false;
  try { solve({...base,...invalid}); } catch { threw=true; }
  check(threw);
}
