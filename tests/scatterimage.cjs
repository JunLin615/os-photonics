"use strict";
const run=require("../os_photonics/scatterimage.cjs");
const cone=require("../os_photonics/solidangle.cjs");
function check(x) { if (!x) throw Error("scatterimage assertion failed"); }
function near(x,y,tol=1e-10) {
  if (!(Math.abs(x-y)<=tol)) throw Error(x+" != "+y);
}
const device={task:"voxeliter",wavelength_nm:532,pitch_nm:20,
  cells:[{ijk:[0,0,0],n:1.5}]};
const magnification=20, irradiance_W_m2=1e6, grid=[-1e-6,0,1e-6];
const base={source:"synthetic",device,axis:[0,0,1],x_axis:[1,0,0],na:.8,
  magnification,irradiance_W_m2,x_m:grid,y_m:grid,
  detector:{shape:[1,1],center_m:[0,0],pitch_m:[2e-6,2e-6]}};
const out=run(base);
// A transverse point dipole has dσ/dΩ = B (1-u_x²), B=3 σsca/(8π).
// After transport its x amplitude is proportional to c cos²φ+sin²φ.
const c=.6, B=out.optical.scattering_nm2*3/(8*Math.PI);
near(out.collected_nm2/out.optical.scattering_nm2,(4-3*c-c**3)/8);
const integral=Math.PI*(2/3*(1-c**1.5)+2/5*(1-c**2.5));
const axial=B*irradiance_W_m2*(integral/(532*magnification))**2;
near(out.stokes_W_m2[1][1][0]/axial,1);
near(out.stokes_W_m2[1][1][1]/axial,1);
const vertical=run({...base,analyzer:[[0,0],[1,0]]});
near(vertical.selected_nm2/(B*Math.PI*(1-c)**3/12),1);
near(vertical.irradiance_W_m2[1][1]/axial,0);
const weights=[.5,1,.5];
let integral_W=0;
out.irradiance_W_m2.forEach((row,j)=>row.forEach((v,i)=>{
  integral_W+=v*weights[i]*weights[j]*1e-12;
}));
near(out.detector.active_W/integral_W,1);
near(out.detector.remaining_W/out.collected_W,1-integral_W/out.collected_W);

// The object origin translates by +50 nm. Inverted image shift is -1 µm.
const moved=run({...base,device:{...device,origin_nm:[50,0,0]}});
for (const j of [0,1])
  near(moved.field_sqrt_W_per_m[1][0][0][j],out.field_sqrt_W_per_m[1][1][0][j]);
near(moved.irradiance_W_m2[1][0]/axial,1);
check(moved.irradiance_W_m2[1][1]<axial);
const circular=run({...base,na:1,device:{...device,polarization:[1,[0,-1],0]}});
const [I,Q,U,V]=circular.stokes_W_m2[1][1];
near(V/I,1);
near(Q/I,0);
near(U/I,0);
near(circular.collected_nm2/circular.optical.scattering_nm2,.5);

// Off-axis collection of a clipped sphere, independently resampled by solidangle.
const sphere={task:"voxeliter",wavelength_nm:532,sphere:{radius_nm:50,
  diameter_cells:3,n:[1.5,.01]}};
const axis=[0,.6,.8];
const image=run({...base,device:sphere,axis});
const reference=cone({...sphere,solver:"iterative",axis,na:.8});
near(image.collected_nm2/reference.collected_nm2,1,1e-8);
const skipped=run({...base,device:{...sphere,max_cells:2}});
check(skipped.status==="source_unresolved" && !skipped.detector);
const empty=run({...base,device:{...device,cells:[{ijk:[0,0,0],n:1}]}});
check(empty.status==="dark" && empty.detector.active_W===0);
const coarse=run({...base,x_m:[-1e-5,1e-5]});
check(coarse.diagnostics.focal_undersampling);
for (const bad of [{x_axis:[0,0,1]},{na:1.01},{analyzer:[[0,1],[1,0]]}]) {
  let rejected=false;
  try { run({...base,...bad}); } catch { rejected=true; }
  check(rejected);
}
