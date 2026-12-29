'use strict';
const fiberband=require('../os_photonics/fiberband.cjs');
const fiberhigher=require('../os_photonics/fiberhigher.cjs');
const check=ok=>{if (!ok) throw Error('unexpected cutoff band');};
const near=(x,y,t=1e-10)=>{if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y);};
const p={source:'synthetic',wavelength_nm:[1500,1600],temperature_K:[280,320],
  valid_nm:[1400,1700],valid_K:[270,330],reference_K:300,n_core:1.8,n_clad:1,
  dn_core_dK:0.0001,dn_clad_dK:0,expansion_per_K:0.00001,radius_nm:396.38};
const r=fiberband(p);
const labels=r=>r.bands.map(b=>b.status).join(',');
check(labels(r)==='higher_modes,unresolved,mixed,unresolved,single_mode');
// Constant materials in wavelength, both thermal effects strictly
// increasing. The two limiting cutoff wavelengths follow directly.
for (const [d,i] of [[-20,1],[20,3]]) {
  const cutoff=2*Math.PI*396.38*(1+d*1e-5)*Math.sqrt((1.8+d*1e-4)**2-1)/r.cutoff_V;
  const [a,b]=r.bands[i].wavelength_nm;
  check(a<=cutoff && cutoff<=b && b-a<=r.resolution_nm);
}
for (const band of r.bands) {
  const [a,b]=band.wavelength_nm;
  for (const w of [a,(a+b)/2,b]) for (const temp of [280,290,300,310,320]) {
    const v=2*Math.PI*396.38*(1+(temp-300)*1e-5)*Math.sqrt((1.8+(temp-300)*1e-4)**2-1)/w;
    check(v>=band.V_bounds[0]-1e-12&&v<=band.V_bounds[1]+1e-12);
  }
}
// n²-m² = 2.24(1-10^-6(T-300)^2). Both ends below cutoff,
// but a temperature near the center admits TE01 and TM01.
const q={...p,wavelength_nm:[1550,1550],radius_nm:396.42,dn_core_dK:0.001,
  dn_clad_dK:0.0018,expansion_per_K:0};
const [mid]=fiberband(q).bands;
check(mid.status==='mixed');
near(mid.midpoint_max.temperature_K,300);
near(mid.midpoint_min.V/mid.midpoint_max.V,Math.sqrt(1-4e-4));
check(fiberhigher(mid.midpoint_min).single_mode);
check(fiberhigher(mid.midpoint_max).modes.length===2);
for (const t of [280,320])
  check(labels(fiberband({...q,temperature_K:[t,t]}))==='single_mode');

// At fixed temperature and wavelength check the independent manufacturing
// bounds with all eight sign combinations.
const errors={...q,temperature_K:[300,300],core_index_error:0.001,
  clad_index_error:0.003,radius_error_nm:1};
const [b]=fiberband(errors).bands;
const values=[];
for (const x of [-1,1]) for (const y of [-1,1]) for (const z of [-1,1])
  values.push(fiberhigher({wavelength_nm:1550,radius_nm:q.radius_nm+x,
    n_core:1.8+0.001*y,n_clad:1+0.003*z}).V);
near(b.V_bounds[0],Math.min(...values));
near(b.V_bounds[1],Math.max(...values));
check(b.status==='mixed');

// A dispersion knot produces two separate crossings.
const table={source:'synthetic',samples:[[1500,1.65,0],[1550,1.81,0],[1600,1.8,0]]};
const tab=fiberband({...p,n_core:table});
check(labels(tab)==='single_mode,unresolved,mixed,unresolved,higher_modes,unresolved,mixed,unresolved,single_mode');
// Even within a single linear material segment, the two factors
// (n-m)/lambda and (n+m)/lambda can have opposing slopes. At the
// harmonic mean of the two endpoints their product rises above cutoff.
const linear=(x,y)=>({source:'synthetic',samples:[[1500,x*1500/1550,0],[1600,y*1600/1550,0]]});
const l=fiberband({...p,temperature_K:[300,300],
  n_core:linear(2.05,1.475),n_clad:linear(1.45,0.275)});
check(labels(l)==='single_mode,unresolved,higher_modes,unresolved,single_mode');
const hm=2/(1/1500+1/1600);
check(l.bands[2].wavelength_nm[0]<hm&&hm<l.bands[2].wavelength_nm[1]);
const fixed={...q,temperature_K:[300,300],radius_nm:r.cutoff_V*1550/(2*Math.PI*Math.sqrt(2.24))};
check(labels(fiberband(fixed))==='unresolved');
for (const bad of [{source:''},{temperature_K:[260,320]},{valid_nm:[1501,1600]},
    {n_core:table,wavelength_nm:[1499,1600]},{core_index_error:0.9},
    {n_core:{...table,samples:[[1500,1.8,0],[1550,1.8,0.001],[1600,1.8,0]]}},
    {radius_error_nm:-1},{expansion_per_K:0.1},{resolution_nm:0}]) {
  let failed=false;
  try {fiberband({...p,...bad});} catch {failed=true;}
  check(failed);
}
