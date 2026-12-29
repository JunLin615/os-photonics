"use strict";
const run=require("../os_photonics/subcylinder.cjs");
const sample={"task":"subcylinder","wavelength_nm":532,"radius_nm":60,"gap_nm":0,"n":[1.5,0.02],"substrate_n":1.5,"polarization":"TM","diameter_cells":4,"tm_cell":"square"};
const calc=change=>run({...sample,diameter_cells:undefined,...change});
function check(ok) { if (!ok) throw Error("subcylinder check failed") }
function near(a,b,tol=1e-9) {if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b)}
const fine=run(sample);
check(fine.status==="computed"&&fine.grid.status==="computed");
near(fine.scattering_nm,16.304702,1e-6);
near(fine.absorption_nm,4.030677,1e-6);
near(fine.grid.total_bias.scattering_nm,-1.037,1e-5);
for (const key in fine.grid.total_bias)
  near(fine.grid.area_shift[key]+fine.grid.remainder[key],fine.grid.total_bias[key]);
const bad=calc({order:5});
check(bad.status==="unresolved");
near(bad.balance_error_nm,0);
const plus=calc({angle_deg:27}),minus=calc({angle_deg:-27});
near(plus.upper_nm,minus.upper_nm);
near(plus.absorption_nm,minus.absorption_nm);
near(plus.supercritical_nm,minus.supercritical_nm);
for (const polarization of ["TE","TM"]) {
  const same=calc({polarization,substrate_n:1,angle_deg:33});
  near(same.scattering_nm,same.homogeneous.scattering_nm);
  near(same.absorption_nm,same.homogeneous.absorption_nm);
  near(same.supercritical_nm,0);
  const clear=calc({polarization,n:1.7,gap_nm:30});
  near(clear.extinction_nm,clear.scattering_nm);
  near(clear.absorption_nm,0);
}

// Independent electrostatic dipole images, tangential field, contact.
// At the j-th step distance from the circle center is R*j/(j+1).
// The reflected image induces the next dipole with relative strength
// rho*eta*((j+1)/(j+2))², eta=(eps−1)/(eps+1).
const x=.0051,R=60,rho=1.25/3.25,eps=1.5**2-.02**2,loss=.06;
const den=(eps+1)**2+loss**2;
const a=(eps**2+loss**2-1)/den,b=2*loss/den;
let re=a,im=b,sum=0;
for (let j=1;j<=40;j++) {
  sum+=im/(j*j);
  [re,im]=[rho*(re*a-im*b),rho*(re*b+im*a)];
}
const low=calc({wavelength_nm:2*Math.PI*R/x,order:18,panels:10});
check(low.status==="computed");
near(low.absorption_nm/(2*Math.PI*x*R*.8**2*sum),1,.00015);

// Dynamic weak absorption: average standing-wave intensity directly
// over the disk by horizontal chords without cylindrical harmonics.
const k=2*Math.PI/532,N=4000;
let area=0;
for (let i=0;i<N;i++) {
  const t=(i+.5)*Math.PI/N,z=R*(Math.cos(t)-1);
  area+=2*R**2*Math.sin(t)**2*(1.04-.4*Math.cos(2*k*z))*Math.PI/N;
}
for (const polarization of ["TE","TM"]) {
  const weak=calc({polarization,n:[1,1e-7]});
  near(weak.absorption_nm/(2e-7*k*area),1,1e-6);
}
