"use strict";
const {threshold,study}=require("../examples/subcylinder_gap.cjs");
function near(a,b,t=1e-7) {
  if (!(Math.abs(a-b)<=t)) throw Error(a+" vs "+b);
}
const x=study(),[a,b]=x.nominal;
near(a.core_pW,598.9060466);
near(b.core_pW,733.7411005);
near(x.shift_pW,0);
near(x.unknown_joint.floor_pW,x.fine_joint.floor_pW);
for (const row of [a,b]) {
  near(row.core_pW,row.background_core_pW+row.scattered_core_pW+row.interference_core_pW);
  near(row.diagnostic_pW,0);
}
const L=.98,H=1.02;
near(x.limits.core_pW.floor_pW,(L*b.core_pW-H*a.core_pW)/2);
near(x.limits.all_upper_pW.floor_pW,0);
near(x.limits.scattered_core_pW.floor_pW,0);
near(x.limits.dark_pW.floor_pW,0);
near(x.unknown_core.floor_pW,0);

// Independent necessary bound: add the B-core>A-core and A-dark>B-dark
// overlap inequalities with weight t cancelling the 20 nm brightness.
// Its remaining positive coefficient multiplies a scale of at least 0.5.
const t=H*a.core_pW/(L*a.dark_pW);
const bound=.5*(L*b.core_pW-t*H*b.dark_pW)/(2*(1+t));
near(bound,16.95242370);
near(x.unknown_joint.floor_pW,bound);
function witness(r,A,B) {
  for (const [i,key] of ["core_pW","dark_pW"].entries()) {
    const y=r.readings_pW[i];
    for (const p of [r.scale20*A[key],r.scale21*B[key]])
      if (!(Math.abs(p-y)<=.02*y+r.floor_pW+1e-8)) throw Error("no common reading");
  }
}
witness(x.unknown_joint,a,b);
near(x.unknown_radius.floor_pW,9.01334582);
witness(x.unknown_radius,x.radii[1][0],b);
near(x.unknown_focus.floor_pW,0);
witness(x.unknown_focus,x.focus[0][0],x.focus[1][1]);
near(threshold([1,2],[2,1],{relative:0}).floor_pW,.25);
near(threshold([1],[2],{min:1,max:1,relative:0}).floor_pW,.5);
