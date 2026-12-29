"use strict";
const run=require("../os_photonics/open2d.cjs");
const finite=require("../os_photonics/finite.cjs");

function check(ok) { if (!ok) throw Error("open2d assertion failed"); }
function near(x,y,tol) {
  if (!(Math.abs(x-y)<=tol)) throw Error(x+" != "+y+" within "+tol);
}
function stripe(n,index=[1.2,0.02]) {
  return {wavelength_nm:532,pitch_nm:120/n,angle_deg:17,directions:64,
    indices:Array.from({length:n},()=>Array(n/2).fill(1).concat(Array(n/2).fill(index))),
    pml_cells:3*n,padding_cells:3*n/2};
}
function converged(input) {
  const out=run(input);
  check(out.status==="converged" && out.relative_residual<=out.rtol);
  return out;
}

const empty=converged({...stripe(2,1),angle_deg:90});
near(empty.scattering_nm,0,0);
near(empty.Ey[0][0][1],-Math.sin(2*Math.PI*30/532),1e-14);
const input=stripe(4);
const short=run({...input,max_iterations:1});
check(short.status==="iteration_limit" && short.relative_residual>short.rtol &&
      !("scattering_nm" in short));

// Analytic first Born strip 0<x<60 nm, -60<z<60 nm. Observe along +x.
const delta=1e-6, k=2*Math.PI/532;
const weak=converged({...stripe(4,Math.sqrt(1+delta)),angle_deg:0});
const sinc=x=>Math.sin(x)/x;
const strength=k*k*delta*60*120;
const amp=sinc(30*k)*sinc(60*k);
const side=weak.far_field[16].F;
near(weak.far_field[0].F[0]/strength,1,2e-6);
near(side[0]/strength,amp*Math.cos(30*k),0.011);
near(side[1]/strength,-amp*Math.sin(30*k),0.005);

// Independent volume integral on identical cells, including the phase sign.
const fine=converged(input), reference=finite(input);
near(fine.scattering_nm/reference.scattering_nm,1,0.015);
near(fine.absorption_nm/reference.absorption_nm,1,0.015);
near(fine.far_field[16].F[1],reference.far_field[16].F[1],0.002);
near(fine.flux_balance_error_nm,0,1e-7);
near(fine.cell_absorption_nm[0][0],0,0);
check(fine.cell_absorption_nm[0][3]>0);

// Refine one control at a time. Hold physical padding and PML fixed on mesh change.
const coarse=converged(stripe(2));
const mismatch=r=>Math.abs(r.flux_scattering_nm-r.scattering_nm);
check(mismatch(fine)<0.3*mismatch(coarse));
check(Math.abs(coarse.scattering_nm-finite(stripe(2)).scattering_nm)>
  3*Math.abs(fine.scattering_nm-reference.scattering_nm));
const thin=converged({...input,pml_cells:4,rtol:1e-6});
const mid=converged({...input,pml_cells:8,rtol:1e-6});
const loose=converged({...input,rtol:1e-6});
near(loose.scattering_nm,fine.scattering_nm,1e-5);
check(Math.abs(loose.scattering_nm-mid.scattering_nm)<
  0.1*Math.abs(mid.scattering_nm-thin.scattering_nm));
for (const bad of [{pitch_nm:0},{indices:[[[1,-1]]]},{padding_cells:0},
  {pml_cells:1},{directions:3},{max_iterations:0},{indices:[[1,2],[1]]}]) {
  let rejected=false;
  try { run({...input,...bad}); } catch { rejected=true; }
  check(rejected);
}
