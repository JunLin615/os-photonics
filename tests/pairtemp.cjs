"use strict";
const solve=require("../os_photonics/pairtemp.cjs");
const dimer=require("../os_photonics/dimer.cjs");
const q={"host_W_mK":0.6,"spheres_W_mK":[1.5,4],"order":32,"atol_K":1e-8,"device":{"radius_nm":50,"gap_nm":25,"indices":[[1.6,0.01],[1.45,0.02]],"wavelength_nm":532,"heat":{"irradiance_W_m2":1000000,"nodes":6}}};
function check(ok){if(!ok)throw Error("pairtemp");}
const a=solve(q),b=solve({...q,order:48});
check(a.status==="computed"&&a.means[0].incident_K>.00024);
check(solve({...q,order:6}).status==="unresolved");
check(solve({...q,device:{...q.device,heat:{...q.device.heat,nodes:2}}}).status==="unresolved");
const heat=dimer(q.device).heat;
const same=solve({...q,spheres_W_mK:[.6,.6]});
for(const [i,m] of same.means.entries()){
  check(Math.abs(a.means[i].volume_K-b.means[i].volume_K)<a.thermal_bound_K);
  const other=heat.spheres[1-i],z=heat.spheres[i].center_z_nm;
  const exact=other.rings.reduce((s,r)=>s+r.power_W*1e9/(4*Math.PI*.6*Math.hypot(r.rho_nm,r.z_nm-z)),0);
  check(Math.abs(m.incident_K-exact)<1e-14);
}
// Unit isolated surface rise from a central point. The other sphere
// becomes isothermal, yielding the grounded image and compensating
// monopole. The heated host-matched sphere creates no reflections.
const point={rings:[{radius_nm:0,mu:0,power_W:4*Math.PI*50e-9}]},dark={rings:[]};
for(const i of [0,1]){
  const r=solve.means(i?[dark,point]:[point,dark],50,25,1,i?[1e12,1]:[1,1e12],32);
  const x=.4;
  check(Math.abs(r.means[i].incident_K+x**4/(1-x*x))<1e-12);
  check(Math.abs(r.means[1-i].volume_K-x)<1e-12);
  check(Math.abs(r.means[i].isolated_volume_K-1.5)<1e-12);
}
