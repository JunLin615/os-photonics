"use strict";
const solve=require("../os_photonics/subvoxel.cjs");
const exact=require("../os_photonics/submie.cjs");
const point=require("../os_photonics/interfacebody.cjs");
const sample={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"sphere":{"center_nm":[0,0,90],"radius_nm":60,"diameter_cells":3,"n":[1.5,0.02]}};
const {sphere,...common}=sample;
function check(x){if(!x) throw Error("subvoxel check failed")}
function near(x,y,t=1e-8){if(!(Math.abs(x-y)<=t)) throw Error(x+" vs "+y)}

// Match volume polarizability, including radiation reaction. The point
// reference uses the incoming phase at the center, our phase is at z=0.
const single={...common,pitch_nm:20,origin_nm:[0,0,32],feedback_rtol:1e-10,
  cells:[{ijk:[0,0,0],n:sphere.n}]};
const R=20*Math.cbrt(3/(4*Math.PI));
const ref=point({...common,semiaxes_nm:[R,R,R],n:sphere.n,height_nm:32,polarization:"p"});
const one=solve(single);
check(one.status==="computed");
for(const key of ["scattering_nm2","upper_nm2","supercritical_nm2","absorption_nm2"])
  near(one[key],ref[key]);
const [x,y]=ref.moment_nm3[0],a=2*Math.PI*32/532;
near(one.moments[0].moment_nm3[0][0],x*Math.cos(a)+y*Math.sin(a));
near(one.moments[0].moment_nm3[0][1],y*Math.cos(a)-x*Math.sin(a));

// Noncoplanar dielectric pair with mixed xz interactions. Rotating the
// sites by 90 degrees along with the incident polarization preserves power.
const pair={...single,cells:[...single.cells,{ijk:[2,1,1],n:1.7}]};
const v=solve(pair),rot=solve({...pair,polarization:"y",
  cells:[...single.cells,{ijk:[-1,2,1],n:1.7}]});
check(v.status==="computed"&&rot.status==="computed");
near(v.balance_error_nm2,0);
near(v.scattering_nm2,rot.scattering_nm2);
near(v.moments[0].moment_nm3[2][0],rot.moments[0].moment_nm3[2][0]);
check(solve({...pair,max_iterations:0}).status==="inner_unresolved");
check(solve({...pair,feedback_steps:0}).status==="feedback_unresolved");
check(solve({...pair,panels:1,quadrature_rtol:1e-9}).status==="quadrature_unresolved");
check(solve({...common,sphere:{...sphere,diameter_cells:5}}).status==="over_budget");

// Five small grids. Keep the center fixed for the equal-volume sensitivity.
const reference=radius_nm=>exact({...common,radius_nm,height_nm:90,n:sphere.n});
const target=reference(60);
check(target.status==="computed");
function raster(d) {
  const cells=[],pitch_nm=120/d,o=(1-d)*pitch_nm/2;
  for(let x=0;x<d;x++) for(let y=0;y<d;y++) for(let z=0;z<d;z++)
    if(Math.hypot(2*x+1-d,2*y+1-d,2*z+1-d)<=d)
      cells.push({ijk:[x,y,z],n:sphere.n});
  return solve({...common,cells,pitch_nm,origin_nm:[o,o,90+o]});
}
const results=[];
for(const d of [2,3,4]) {
  const r=solve({...sample,sphere:{...sphere,diameter_cells:d}});
  check(r.status==="computed");
  near(r.absorption_nm2,r.sphere.integrated_absorption_nm2);
  near(r.sphere.occupied_nm3,4*Math.PI*60**3/3);
  const bias=r.scattering_nm2-target.scattering_nm2;
  near(bias,[-6.952746,-2.742901,-1.674075][d-2],1e-5);
  const row={d,bias,absorption_bias:r.absorption_nm2-target.absorption_nm2};
  if(d!==2) {
    const grid=raster(d),matched=reference(Math.cbrt(3*grid.diagnostics.volume_nm3/(4*Math.PI)));
    check(grid.status==="computed"&&matched.status==="computed");
    row.volume_shift=matched.scattering_nm2-target.scattering_nm2;
    row.remainder=grid.scattering_nm2-matched.scattering_nm2;
    near(row.remainder,[-15.138289,-1.759538][d-3],1e-5);
  }
  results.push(row);
}
if(require.main===module) console.log(JSON.stringify(results));
