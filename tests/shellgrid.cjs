"use strict";
const shellgrid=require("../os_photonics/shellgrid.cjs");
const voxeliter=require("../os_photonics/voxeliter.cjs");
function check(ok,msg) {if (!ok) throw Error(msg)}
function near(a,b,tol=1e-9) {check(Math.abs(a-b)<=tol,a+" differs from "+b)}
const sample={"task":"shellgrid","wavelength_nm":532,"radius_nm":60,"core_radius_nm":32,"core_n":[1.7,0.03],"shell_n":[1.3,0.01],"diameter_cells":4};
const run=change=>shellgrid({...sample,...change});
const table=typeof process!=="undefined"&&process.argv.includes("--table");
let previous=Infinity, forward=Infinity, base;
for (const diameter_cells of table?[2,3,4,5,6]:[2,3,4]) {
  const result=run({diameter_cells});
  const {geometry,cells,ordered,separate,differences:d}=result;
  check(result.status==="computed","incomplete grid");
  near(geometry.core_volume_nm3,4*Math.PI*32**3/3,1e-8);
  near(geometry.shell_volume_nm3,4*Math.PI*(60**3-32**3)/3,1e-8);
  for (const {core_fraction:c,shell_fraction:s,background_fraction:b} of cells) {
    check(Math.min(c,s,b)>=0,"negative volume");
    near(c+s+b,1,1e-14);
    if (diameter_cells===2) near(c,Math.PI/6*(32/60)**3,1e-14);
  }
  for (const m of [ordered,separate]) {
    near(m.static_loss_error,0,1e-14);
    near(m.partition_l1_nm2,0);
    near(m.core_absorption_nm2+m.shell_absorption_nm2,m.absorption_nm2);
  }
  for (const k of ["core_absorption_nm2","shell_absorption_nm2"])
    near(cells.reduce((a,t)=>a+t[k],0),ordered[k]);
  for (const k in d.total) {
    near(d.volume[k],0,1e-8);
    near(d.total[k],d.volume[k]+d.mixing[k]+d.control_remainder[k]);
  }
  check(Math.abs(d.total.scattering_nm2)<previous&&ordered.forward_error<forward,
    "spatial refinement failed for synthetic case");
  previous=Math.abs(d.total.scattering_nm2);
  forward=ordered.forward_error;
  if (diameter_cells===4) base=result;
  if (table) console.log(diameter_cells,cells.length,d.total,d.mixing.scattering_nm2,forward);
}
check(base.ordered.forward_error<0.0012,"forward phase");
near(base.differences.total.scattering_nm2,-13.31233,1e-4);
near(base.differences.mixing.scattering_nm2,3.17319,1e-4);
near(base.differences.total.core_absorption_nm2,-4.89405,1e-4);
near(base.differences.total.shell_absorption_nm2,-2.02912,1e-4);
near(voxeliter(JSON.parse(JSON.stringify(base.ordered.device))).scattering_nm2,
     base.ordered.scattering_nm2);
const tight=run({rtol:1e-12,polar_nodes:12,azimuth_nodes:24});
near(tight.ordered.scattering_nm2,base.ordered.scattering_nm2,1e-7);
const small={diameter_cells:2};
const same=run({...small,core_n:sample.shell_n});
for (const x of Object.values(same.differences.mixing)) near(x,0);
near(same.ordered.core_absorption_nm2/same.ordered.absorption_nm2,(32/60)**3);
near(run({...small,core_n:1.7}).ordered.core_absorption_nm2,0);
near(run({...small,shell_n:1.3}).ordered.shell_absorption_nm2,0);
near(run({...small,core_n:1.33,shell_n:1.33,background_n:1.33}).ordered.scattering_nm2,0);
for (const change of [{max_cells:8},{max_iterations:1},{polar_nodes:2,azimuth_nodes:3}]) {
  const result=run(change);
  check(result.status==="unresolved"&&!result.differences,"false convergence");
}
