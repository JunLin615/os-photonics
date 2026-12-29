"use strict";
const solve = require("../os_photonics/polarimetry.cjs");
const base = {kind:"synthetic",source:"generated",instrument:"ideal",specimen:"beam"};
const run = observations => solve({...base,observations});
function near(x,y) {
  if (!Number.isFinite(x) || Math.abs(x-y)>1e-11) throw Error(x+" != "+y);
}
function check(ok) { if (!ok) throw Error("polarimetry check failed"); }
function fails(rows) {
  try { run(rows); } catch { return; }
  throw Error("accepted invalid input");
}
function row(id,response,power_W,sigma_W=0.1,split="fit") {
  return {id,response,power_W,sigma_W,split};
}

// Fixed lab xy, exp(-iwt). Jones (1,-i) gives Cxy=i, hence V=+2.
const x = row("x",[0.5,0.5,0,0],1), y = row("y",[0.5,-0.5,0,0],1);
const d = row("d",[0.5,0,0.5,0],1), a = row("a",[0.5,0,-0.5,0],1);
const plus = row("+",[0.5,0,0,0.5],2), minus = row("-",[0.5,0,0,-0.5],0);
const six = [x,y,d,a,plus,minus];
const circular = run(six);
check(circular.status==="boundary" && circular.holdout_chi2===null);
near(circular.stokes_W[3],2);
near(circular.fit_dof,2);
near(circular.condition_2,Math.sqrt(3));
for (let i=0;i<4;i++) for (let j=0;j<4;j++)
  near(circular.covariance_W2[i][j],i===j ? (i===0 ? 0.02/3 : 0.02) : 0);

// Heteroscedastic repeats of the same analyzer. Weighted mean = 1.2 W.
const repeat = row("repeat",x.response,2,0.2);
const validation = row("blind",minus.response,1.5,0.1,"holdout");
const weighted = run([x,y,d,{...plus,power_W:1.5},repeat,validation]);
[2.2,0.2,-0.2,0.8].forEach((expected,i)=>near(weighted.stokes_W[i],expected));
near(weighted.fit_chi2,20);
near(weighted.holdout_chi2,64);
near(weighted.residuals.at(-1).z,-8);
check(weighted.status==="physical");

// A holdout cannot supply the missing dimension, even with tiny uncertainty.
const linear = run([x,y,d,a,{...validation,sigma_W:1e-10}]);
check(linear.rank===3 && linear.status==="rank_deficient" && linear.stokes_W===null);
check(run([x]).rank===1);
const nonphysical = run([x,y,d,{...plus,power_W:2.5}]);
near(nonphysical.stokes_W[3],3);
near(nonphysical.degree_of_polarization,1.5);
near(nonphysical.physical_margin_W,-1);
check(nonphysical.status==="nonphysical");
fails([...six,{...x,split:"holdout"}]);
fails([{...x,sigma_W:0}]);
fails([{...x,response:[0.5,0.5,0.5,0]}]);
fails([validation]);
