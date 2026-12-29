"use strict";
const run=require("../os_photonics/ellipsoid.cjs");
const voxeliter=require("../os_photonics/voxeliter.cjs");
function check(x) {if (!x) throw Error("ellipsoid check failed")}
function near(a,b,tol=1e-10) { if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b) }
const sample={"task":"ellipsoid","semiaxes_nm":[40,20,20],"n":[1.5,0.01],"wavelength_nm":10000,"diameter_cells":6};
const staticCase={...sample,diameter_cells:undefined};
const target=run(staticCase).target;
// Closed prolate and oblate forms independent of the general quadrature.
const e=Math.sqrt(.75),xi=Math.sqrt(3);
const L=(1-e*e)/(2*e**3)*(Math.log((1+e)/(1-e))-2*e);
near(target.depolarization[0],L);
near(target.depolarization[1],(1-L)/2);
near(target.depolarization[2],(1-L)/2);
const oblate=run({...staticCase,semiaxes_nm:[20,20,10]}).target;
near(oblate.depolarization[2],(1+xi**2)/xi**3*(xi-Math.atan(xi)));
const sphere=run({...staticCase,semiaxes_nm:[20,20,20],background_n:1.2,n:1.8});
for (const ch of sphere.target.channels) {
  near(ch.moment_nm3[0],20**3*(1.5**2-1)/(1.5**2+2));
  near(ch.absorption_nm2,0);
}
const tri=run({...staticCase,semiaxes_nm:[12,20,37]}).target;
check(tri.channels[0].scattering_nm2<tri.channels[1].scattering_nm2&&
  tri.channels[1].scattering_nm2<tri.channels[2].scattering_nm2);
near(tri.sum_error,0);
const k=2*Math.PI/sample.wavelength_nm;
for (const c of target.channels)
  near(c.absorption_nm2,4*Math.PI*k*c.moment_nm3[1]);

const model=run(sample),long=run({...sample,wavelength_nm:20000});
check(model.status==="computed"&&long.status==="computed");
model.runs.forEach((r,i)=>{
  const h=long.runs[i];
  near(r.scattering_nm2/h.scattering_nm2,16,.002);
  near(r.absorption_nm2/h.absorption_nm2,2,.0003);
  near(target.channels[i].scattering_nm2/long.target.channels[i].scattering_nm2,16);
  near(target.channels[i].absorption_nm2/long.target.channels[i].absorption_nm2,2);
  r.net_moment_nm3.forEach((z,j)=>{ if (i!==j) near(Math.hypot(...z),0) });
  const {volume,aspect,remainder,total}=r.differences;
  for (const key of ["scattering_nm2","absorption_nm2"])
    near(total[key],volume[key]+aspect[key]+remainder[key]);
});
const replay=voxeliter({...model.device,direction:model.runs[2].direction,polarization:[0,0,1]});
near(replay.absorption_nm2,model.runs[2].absorption_nm2);
const cube=run({...sample,diameter_cells:4});
const fine=run({...sample,diameter_cells:8});
near(cube.geometry.volume_error_nm3,fine.geometry.volume_error_nm3);
near(cube.runs[0].scattering_nm2/cube.runs[1].scattering_nm2,1);
near(cube.runs[0].scattering_nm2/target.channels[0].scattering_nm2,.679031,1e-6);
near(fine.runs[0].scattering_nm2/target.channels[0].scattering_nm2,.918325,1e-6);
check(run({...sample,max_cells:8}).status==="unresolved");
check(run({...sample,max_iterations:0}).status==="unresolved");
check(run({...sample,semiaxes_nm:[40,1,1]}).status==="empty_grid");
