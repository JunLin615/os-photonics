"use strict";
const run=require("../os_photonics/spheroid.cjs");
const mie=require("../os_photonics/mie.cjs");
const ellipsoid=require("../os_photonics/ellipsoid.cjs");
const sample={"task":"spheroid","equatorial_nm":85,"polar_nm":100,"n":[1.5,0.02],"wavelength_nm":532,"diameter_cells":6};
const calc=change=>run({...sample,diameter_cells:undefined,...change});
function check(ok) {if (!ok) throw Error("spheroid check failed")}
function near(a,b,tol=1e-10) {if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b)}

// Sphere at dynamic size, real host and absorbing inclusion. Check both
// complex components, not only integrated intensities.
const params={...sample,diameter_cells:undefined,equatorial_nm:100,background_n:1.2,
  angles_deg:[0,35,90,153,180]};
const ball=run(params),ref=mie({...params,radius_nm:100});
check(ball.status==="computed");
for (const key of ["scattering_nm2","absorption_nm2","extinction_nm2"])
  near(ball[key]/ref[key],1);
ref.angular.forEach(({S1,S2},i)=>{
  for (const j of [0,1]) {
    near(ball.angular[i].S1[j],S1[j]);
    near(ball.angular[i].S2[j],S2[j]);
  }
});

// A real-index oblate body should have no net inward flux.
const clear=calc({equatorial_nm:120,n:1.5});
check(clear.status==="computed");
near(clear.absorption_nm2,0,1e-7);
near(clear.scattering_nm2/clear.extinction_nm2,1,2e-7);
const matched=calc({n:1});
check(matched.status==="computed"&&matched.scattering_nm2===0);
const slow=calc({wavelength_nm:40000});
const stat=ellipsoid({...sample,semiaxes_nm:[85,85,100],wavelength_nm:40000,
  diameter_cells:undefined}).target.channels[0];
near(slow.scattering_nm2/stat.scattering_nm2,1,2e-4);
near(slow.absorption_nm2/stat.absorption_nm2,1,2e-4);

const result=run(sample);
check(result.status==="computed"&&result.voxel.status==="converged");
near(result.scattering_nm2,6028.477,.001);
near(result.absorption_nm2,1536.616,.001);
near(result.voxel.difference.scattering_nm2,-1470.632,.001);
check(result.diagnostics.order_change.field_relative_l2<1e-6);
check(result.diagnostics.sampling_change.field_relative_l2<1e-7);
const low=calc({order:4,diameter_cells:4});
check(low.status==="unresolved"&&!low.voxel.difference);
let rejected=false;
try {calc({polar_nm:200})} catch {rejected=true}
check(rejected);
