"use strict";
const run=require("../os_photonics/dimer.cjs");
const mie=require("../os_photonics/mie.cjs");
const nearfield=require("../os_photonics/nearfield.cjs");
const sample={"task":"dimer","radius_nm":50,"gap_nm":25,"indices":[[1.6,0.01],[1.45,0.02]],"wavelength_nm":532,"diameter_cells":4};
const calc=change=>run({...sample,diameter_cells:undefined,...change});
function near(a,b,tol=1e-9) { if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b) }
function check(ok) { if (!ok) throw Error("dimer check failed") }

// Make the second sphere invisible and translate the isolated Mie
// solution by the incident and outgoing plane-wave phases.
const single=calc({indices:[sample.indices[0],1]});
const ref=mie({...sample,n:sample.indices[0]});
near(ref.absorption_nm2,single.sphere_absorption_nm2[0]);
near(single.sphere_absorption_nm2[1],0);
near(ref.scattering_nm2,single.scattering_nm2);
ref.angular.forEach((row,j)=>{
  const phi=2*Math.PI/sample.wavelength_nm*single.centers_nm[0]*(1-Math.cos(row.angle_deg*Math.PI/180));
  for (const key of ["S1","S2"]) {
    const [a,b]=row[key];
    near(single.angular[j][key][0],a*Math.cos(phi)-b*Math.sin(phi));
    near(single.angular[j][key][1],a*Math.sin(phi)+b*Math.cos(phi));
  }
});
const slow=calc({indices:[1.5,1],wavelength_nm:10000});
near(slow.midpoint_Ex[0],1-(50/62.5)**3*(1.5**2-1)/(1.5**2+2),2e-4);

const result=run(sample),reverse=calc({indices:sample.indices.slice().reverse()});
check(result.status==="computed"&&result.voxel.status==="converged");
near(result.balance_error_nm2,0);
near(result.extinction_nm2,reverse.extinction_nm2);
check(Math.abs(result.absorption_nm2-reverse.absorption_nm2)>10);
near(result.midpoint_Ex[0],.789102,1e-6);
check(Math.abs(result.midpoint_Ex[0]-result.single_pass_Ex[0])>.01);
const clear=calc({indices:[1.6,1.5]});
near(clear.extinction_nm2,clear.scattering_nm2);

// Independent dense solve for the voxel estimate at exactly the same point.
const small=calc({diameter_cells:3,order:8});
const dense=nearfield({device:small.voxel.device,points_nm:[[0,0,0]]});
for (const i of [0,1]) near(dense.samples[0].total.E[0][i],small.voxel.midpoint_Ex[i]);
near(result.voxel.difference.field_error,.02511524,1e-7);
const close=calc({gap_nm:1});
check(close.status==="unresolved"&&close.diagnostics.order_change.field_error>.001);
near(close.balance_error_nm2,0);
const higher=calc({order:14});
near(higher.midpoint_Ex[0],result.midpoint_Ex[0],1e-5);
let rejected=false;
try { calc({gap_nm:0}) } catch { rejected=true }
check(rejected);

const heat={irradiance_W_m2:1e6,nodes:6};
const thermal=calc({heat});
check(thermal.heat.status==="computed");
near(thermal.heat.total_W/1e-12,result.absorption_nm2,1e-8);
thermal.heat.spheres.forEach((sphere,i)=>{
  near(sphere.volume_nm3,4*Math.PI*sample.radius_nm**3/3,1e-7);
  near(sphere.absorption_nm2,result.sphere_absorption_nm2[i],1e-8);
  near((sphere.facing_W+sphere.outer_W)/sphere.power_W,1);
  let total=0,first=0,facing=0;
  for (const ring of sphere.rings) {
    const flux=(ring.xz_W_m3+ring.yz_W_m3)*.5e-27*ring.volume_nm3;
    near(flux/ring.power_W,1);
    first+=ring.z_nm*flux;
    total+=flux;
    if ((ring.z_nm-sphere.center_z_nm)*sphere.center_z_nm<0) facing+=flux;
  }
  near(total/sphere.power_W,1);
  near(first/total,sphere.centroid_nm[2]);
  near(facing/sphere.facing_W,1);
});
near(thermal.heat.spheres[1].centroid_nm[2],62.99903261,1e-6);
const coarse=calc({heat:{...heat,nodes:2}});
check(coarse.status==="computed"&&coarse.heat.status==="unresolved");
check(calc({heat,gap_nm:1}).heat.status==="unresolved");

// Perturb a matched host by an infinitesimal kappa. Both meridians
// at every ring approach the same plane-wave loss density.
const weak=calc({heat,indices:[[1,1e-8],1]});
const uniform=heat.irradiance_W_m2*1e9*2*Math.PI/532*2e-8;
for (const q of weak.heat.spheres[0].rings) {
  near(q.xz_W_m3/uniform,1,1e-7);
  near(q.yz_W_m3/uniform,1,1e-7);
}
check(weak.heat.spheres[1].power_W===0&&weak.heat.spheres[1].centroid_nm===null);

// Isolated lossy sphere, compare all meridians with static internal
// field 3/(epsilon+2), independent of the modal loss factors.
const isolated=calc({heat,wavelength_nm:10000,indices:[[1.5,.03],1]});
const density=heat.irradiance_W_m2*1e9*2*Math.PI/10000*.09*9/((1.5**2-.03**2+2)**2+.09**2);
for (const q of isolated.heat.spheres[0].rings) {
  near(q.xz_W_m3/density,1,.0015);
  near(q.yz_W_m3/density,1,.0015);
}

// Full-cube and partial grids have the same physical particle centers.
// The center sample is fixed even when the dipole lattice is shifted.
const partial=run({...sample,voxel_fill:"partial",heat});
check(partial.status==="computed"&&partial.heat.status==="computed");
check(JSON.stringify(partial.heat)===JSON.stringify(thermal.heat));
const v=partial.voxel;
check(v.status==="converged"&&v.cells===128&&v.probe_status==="exterior");
for (let i=0;i<2;i++) {
  const sum=v.fractions.reduce((s,f,j)=>s+(v.owners[j]===i?f:0),0);
  near(sum*v.pitch_nm**3,4*Math.PI*sample.radius_nm**3/3,1e-7);
  near(v.centers_nm[i],partial.centers_nm[i]);
  check(Math.abs(v.difference.sphere_absorption_nm2[i])<
    Math.abs(result.voxel.difference.sphere_absorption_nm2[i]));
}
near(v.absorption_nm2,v.sphere_absorption_nm2[0]+v.sphere_absorption_nm2[1]);
near(v.difference.vector_error,.05733489,1e-7);
check(v.difference.vector_error>result.voxel.difference.vector_error);

const shift=[.25,0,0];
const shifted=calc({diameter_cells:3,voxel_shift_cells:shift,order:8}).voxel;
const probe=nearfield({device:shifted.device,points_nm:[[0,0,0]]}).samples[0];
for (let j=0;j<3;j++) for (let i=0;i<2;i++)
  near(probe.total.E[j][i],shifted.midpoint_E[j][i]);
check(shifted.difference.cross_field>.001);
const blocked=calc({diameter_cells:3,voxel_fill:"partial",voxel_shift_cells:[0,0,.25]}).voxel;
check(blocked.probe_status==="covered_by_cube"&&blocked.midpoint_E===null);
check(blocked.difference.field_error===null&&Number.isFinite(blocked.difference.absorption_nm2));
const shared=calc({diameter_cells:4,gap_nm:10,voxel_fill:"partial",order:8});
check(shared.voxel.status==="shared_cell"&&!shared.voxel.difference);
