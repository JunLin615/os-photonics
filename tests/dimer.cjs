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
