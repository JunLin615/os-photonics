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

// TM with a non-vacuum host. First-order scattering along the transverse
// direction vanishes. A single cell has two z bonds of half contrast each.
const background_n=1.2;
const small={polarization:"TM",wavelength_nm:532,pitch_nm:26,background_n,
  indices:[[background_n*Math.sqrt(1+delta)]],directions:16};
const tm=converged(small);
check(tm.Hy.length===1 && !("Ey" in tm));
const leading=delta*4*Math.sin(k*background_n*26/2)**2;
near(tm.far_field[0].F[0]/leading,1,2e-6);
near(Math.hypot(...tm.far_field[4].F)/leading,0,2e-6);
near(tm.absorption_nm,0,0);
const blank=converged({...small,indices:[[background_n]]});
near(blank.Hy[0][0][0],1,0);
near(blank.scattering_nm,0,0);

// Compare complex Hy amplitudes with the analytic circular cylinder.
// Equal-area 4x4 raster, 12 occupied cells. Geometry is still stair-stepped.
const cylinder=require("../os_photonics/cylinder.cjs");
const disk={polarization:"TM",wavelength_nm:532,angle_deg:30,
  directions:128,n:[1.5,.04],radius_nm:50};
const analytic=cylinder(disk);
const axis=[-3,-1,1,3];
const raster={...disk,pitch_nm:50*Math.sqrt(Math.PI/12),pml_cells:12,padding_cells:5,
  indices:axis.map(z=>axis.map(x=>x*x+z*z<=16 ? disk.n : 1))};
const approx=converged(raster);
near(approx.scattering_nm,analytic.scattering_nm,.68);
near(approx.absorption_nm,analytic.absorption_nm,.69);
near(approx.flux_balance_error_nm,0,1e-6);
for (const [i,{F}] of approx.far_field.entries()) {
  const [a,b]=analytic.far_field[i].F;
  near(Math.hypot(F[0]-a,F[1]-b),0,.055);
}
const losses=approx.cell_absorption_nm.flat();
near(losses.reduce((a,b)=>a+b,0),approx.absorption_nm,1e-12);
losses.forEach((v,i)=>check(raster.indices.flat()[i]===1 ? v===0 : v>0));
const tight=converged({...raster,rtol:1e-10});
const thicker=converged({...raster,pml_cells:18});
near(tight.scattering_nm,approx.scattering_nm,1e-6);
near(thicker.scattering_nm,approx.scattering_nm,.001);
check(run({...raster,max_iterations:1}).status==="iteration_limit");

// Absolute SI powers with unequal loss on each side of a shared interface.
const spec={source:"synthetic",incident_W_m2:1000,length_y_m:1e-3,center_m:[1e-6,2e-6,3e-6]};
const model={wavelength_nm:532,pitch_nm:30,angle_deg:15,background_n:1.1,directions:32,
  indices:[[[1.4,.03],[1.2,.04]],[1,1.2]],absorption:spec};
for (const polarization of ["TE","TM"]) {
  const r=converged({...model,polarization}), a=r.absorption;
  const {grid,power_W,half_cell_W}=a;
  check(grid.frame==="bench" && grid.shape.join(",")==="2,1,2");
  near(grid.origin_m[0],1e-6-30e-9,1e-20);
  near(grid.origin_m[1],2e-6-5e-4,1e-18);
  near(grid.origin_m[2],3e-6-30e-9,1e-20);
  near(a.incident_E_V_m*a.incident_H_A_m/2,1000,1e-10);
  const volume=30e-9*30e-9*1e-3;
  near(grid.generation_W_m3.reduce((s,x)=>s+x*volume,0),a.total_W,1e-22);
  near(a.total_W,r.absorption_nm*1e-9,1e-22);
  near(a.cell_l1_error_W,0,1e-22);
  near(a.flux_error_W,0,1e-15);
  check(power_W[0]>0 && power_W[1]>0 && power_W[2]===0 && power_W[3]===0);
  if (polarization==="TM") {
    near(half_cell_W.x_plus[0]/half_cell_W.x_minus[1],1.4*.03/(1.2*.04),1e-12);
    for (let i=0;i<4;i++) near(Object.values(half_cell_W).reduce((s,p)=>s+p[i],0),power_W[i],1e-22);
    const twice=converged({...model,polarization,absorption:{...spec,length_y_m:.002}}).absorption;
    near(twice.total_W/a.total_W,2,1e-12);
  } else {
    const e=a.field.Ey_V_m[0][0];
    const sigma=2*Math.PI/(532e-9*376.730313)*2*1.4*.03;
    near(power_W[0],sigma*(e[0]**2+e[1]**2)*volume/2,1e-22);
  }
}

// In a uniform medium Hy propagates toward +z and +x. Differencing
// introduces the exact sinc factor and face phase in Ex and Ez.
const host=converged({...model,indices:[[1.1]],polarization:"TM",angle_deg:30}).absorption;
const step=k*1.1*30;
for (const [entry,direction,sign] of [[host.field.Ex_V_m[1][0],Math.cos(Math.PI/6),1],
                                      [host.field.Ez_V_m[0][1],.5,-1]]) {
  const t=step*direction/2;
  const scale=sign*host.incident_E_V_m*direction*sinc(t);
  near(entry[0],scale*Math.cos(t),1e-10);
  near(entry[1],scale*Math.sin(t),1e-10);
}
near(host.total_W,0,0);
check(!("absorption" in run({...model,max_iterations:1})));
for (const change of [{incident_W_m2:-1},{length_y_m:0},{source:""},{center_m:[0,0]}]) {
  let rejected=false;
  try { run({...model,absorption:{...spec,...change}}); } catch { rejected=true; }
  check(rejected);
}

// On-site radiative Green function of an infinite square lattice
// below its first saddle. The elliptic integral is evaluated by AGM.
{
  const spectrum=require("../os_photonics/plateescape.cjs");
  const step=.8;
  let a=1,b=1-step*step/4;
  for(let i=0;i<8;i++) [a,b]=[(a+b)/2,Math.sqrt(a*b)];
  const point=spectrum([{x:0,z:0,source:[1,0]}],step,1,1,true,1,0,2);
  near(point.scattering_nm,1/(4*a),1e-12);
  near(point.upper_nm,point.ordinary_nm,1e-12);
  near(point.supercritical_nm,0,1e-15);
}
