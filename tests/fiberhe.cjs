'use strict';
const fiberhe=require('../os_photonics/fiberhe.cjs');
const fiber=require('../os_photonics/fiber.cjs');
function check(ok) { if (!ok) throw Error('unexpected HE11 result'); }
function near(a,b,t=1e-8) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const input={wavelength_nm:1550,n_core:1.45,n_clad:1.444,radius_nm:4100,
  points_nm:[[0,0],[4100,0]]};
const r=fiberhe(input);

const lp=fiber({...input,waist_nm:5000});
check(lp.b-r.b>0.001 && r.longitudinal_electric_fraction>0.001);
const weak={...input,n_core:1.444006,radius_nm:4100*Math.sqrt(1000)};
const limit=fiberhe(weak),scalar=fiber({...weak,waist_nm:weak.radius_nm});
near(limit.b,scalar.b,2e-6);
near(limit.core_power_fraction,scalar.core_power_fraction,1e-6);

const wire={...input,radius_nm:350,n_core:1.8,n_clad:1};
const q=fiberhe(wire);
check(q.longitudinal_electric_fraction>0.25 && q.diagnostics.interface_jump<1e-10);
near(q.dispersion.group_index,q.dispersion.energy_group_index,1e-7);

// Direct transverse field samples on both sides, with the axial
// derivative evaluated as i beta. Check both Maxwell curl equations.
const Z=376.730313668,k=2*Math.PI/1550,step=0.01;
for (const [x,y,n] of [[140,170,1.8],[430,360,1]]) {
  const fields=fiberhe({...wire,points_nm:[[x,y],[x+step,y],[x-step,y],[x,y+step],[x,y-step]]}).fields;
  for (const electric of [true,false]) {
    const F=fields.map(f=>electric?f.E_V_m:f.H_A_m);
    const other=electric?fields[0].H_A_m:fields[0].E_V_m;
    const factor=electric?k*Z:-k*n*n/Z;
    for (let i=0;i<3;i++) for (let m=0;m<2;m++) {
      const d=(axis,j)=>axis===2?q.beta_rad_per_nm*(m?1:-1)*F[0][j][1-m]:
        (F[2*axis+1][j][m]-F[2*axis+2][j][m])/(2*step);
      const a=(i+1)%3,b=(i+2)%3;
      near((d(a,b)-d(b,a))/factor/Math.max(...other.flat().map(Math.abs)),
        (m?1:-1)*other[i][1-m]/Math.max(...other.flat().map(Math.abs)),1e-7);
    }
  }
}

// Integrate Cartesian Poynting flux using midpoint radial bins and
// two orthogonal rays to average all quadratic angular harmonics.
const dr=0.5,points_nm=[];
for (let j=0;j<7000;j++) {
  const x=(j+0.5)*dr;
  points_nm.push([x,0],[0,x]);
}
const slice=fiberhe({...wire,points_nm,polarization_rad:0.36});
let power=0;
slice.fields.forEach(({E_V_m:e,H_A_m:h},i)=>{
  power+=Math.PI*(Math.floor(i/2)+0.5)*(dr*1e-9)**2*(e[0][0]*h[1][0]-e[1][0]*h[0][0])/2;
});
near(power,1,1e-6);

// Scaling both indices with the same fractional slope is equivalent
// to a first-order rescaling of frequency by (1+0.03).
const material=n=>({source:'synthetic slope',samples:[[1395,n*1.003,0],[1705,n*0.997,0]]});
const disp=fiberhe({...wire,n_core:material(1.8),n_clad:material(1)});
near(disp.dispersion.group_index,1.03*q.dispersion.group_index,1e-7);
near(disp.dispersion.slope_minus_energy,0,1e-7);
const edge=fiberhe({...wire,n_core:{source:'synthetic',samples:[[1550,1.8,0],[1600,1.7,0]]}});
check(edge.dispersion.status==='material_knot_or_edge');
for (const bad of [{n_core:[1.8,0.1]},{radius_nm:10},{n_core:material(1.8),wavelength_nm:1100}]) {
  let failed=false;
  try {fiberhe({...wire,...bad});} catch {failed=true;}
  check(failed);
}
