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

// Compare all Stokes components against the exact Fourier sector
// integral for homogeneous space, both outward normals.
const cylinder=require("../os_photonics/cylinder.cjs");
const stokes=[1,.2,.3,-.7];
for (const side of ["upper","substrate"]) {
  const request={...sample,angle_deg:17,substrate_n:1,diameter_cells:undefined};
  const test=run({...request,collection:{side,na:.5,stokes}}).collection;
  const exact=cylinder({...request,max_order:12,collection:{stokes,
    axis_deg:side==="upper"?180:0,half_angle_deg:30}}).collection;
  check(test.status==="computed");
  test.stokes_nm.forEach((x,i)=>near(x,exact.stokes_nm[i]));
}

// Compare integration in observation angle with the existing spectral
// variable integrals on both sides of the critical point.
const top=calc({collection:{side:"upper",na:1,stokes:[1,1,0,0]}}).collection;
const bottom=calc({collection:{na:1.5,stokes:[1,1,0,0]}}).collection;
near(top.width_nm,fine.upper_nm);
near(bottom.ordinary_nm,fine.ordinary_nm);
near(bottom.supercritical_nm,fine.supercritical_nm);
near(top.fraction+bottom.fraction,1);

const experiment={"task":"subcylinder","wavelength_nm":532,"radius_nm":60,"gap_nm":0,"n":[1.5,0.02],"substrate_n":1.5,"polarization":"TM","collection":{"na":1.4,"inner_na":1,"angles_deg":[0,30,55],"stokes":[1,0,1,0],"irradiance_W_m2":1000,"length_y_m":0.001}};
const pupil=run(experiment).collection;
check(pupil.status==="computed");
near(pupil.ordinary_nm,0);
near(pupil.power_W*1e9,6.9361925,1e-7);
near(pupil.rays[2].power_W_per_rad*1e9,6.05513986,1e-7);
check(run({...experiment,order:5}).collection.status==="unresolved");

// Supercritical radiation of a weak small disk at contact. Its x and y
// electric line dipoles have equal excitation. With w=i u, the substrate
// projection and Fresnel factors give Ep/Es=m*w*(v+w)/(v+m²*w).
const m=1.5,u=Math.sqrt(.75*m*m-1),v=m/2,D=v*v+(m*m*u)**2;
const weak=calc({wavelength_nm:2*Math.PI*R/x,n:1.0001,
  collection:{na:m,angles_deg:[60],stokes:[1,0,1,0]}});
const [I,Q,U,V]=weak.collection.rays[0].stokes_nm_per_rad;
near(U/(I-Q),m*u*u*v*(m*m-1)/D,1e-4);
near(-V/(I-Q),m*u*(v*v+m*m*u*u)/D,1e-4);
const lineY=(Math.PI*x*x*(1.0001**2-1)*.8)**2*4*v*v/(v*v+u*u)*
  Math.exp(-2*x*u)/(8*Math.PI*x/R);
near((I-Q)/lineY,1,1e-4);
for (const collection of [{na:1.6},{na:.5,inner_na:.6},{na:1,stokes:[1,1,1,0]},
    {na:1,angles_deg:[90]},{na:1,length_y_m:1}]) {
  let rejected=false;
  try { calc({collection}) } catch { rejected=true }
  check(rejected);
}


// Finite line source. For a homogeneous cylinder centered at the focus,
// integrate the retained signed harmonics exactly. Flat incident angular
// density multiplies mode l by sinc(l*half). Only the overlap of the
// receiving and illumination sectors contributes to the cross term.
const fan={"task":"subcylinder","wavelength_nm":532,"radius_nm":60,"gap_nm":20,"n":[1.5,0.02],"substrate_n":1.5,"polarization":"TM","beam":{"illumination_na":0.6,"na":1,"incident_W_per_m":0.001}};
const beam=fan.beam;
const sinc=x=>x===0?1:Math.sin(x)/x;
const half=Math.asin(beam.illumination_na),span=2*half;
for (const polarization of ["TE","TM"]) {
  const uniform={...fan,polarization,substrate_n:1};
  const {orders}=cylinder({...uniform,max_order:12});
  const start=Math.asin(.2),end=Math.asin(.85);
  const exact=run({...uniform,beam:{...beam,inner_na:.2,na:.85,focus_z_nm:-80}});
  const sector=(l,b)=>2*(b*sinc(l*b)-start*sinc(l*start));
  let cross=0,scattered=0;
  for (let l=-12;l<=12;l++) {
    const [x,y]=orders[Math.abs(l)].a;
    cross+=2*x*sinc(l*half)*sector(l,half)/Math.PI;
    for (let j=-12;j<=12;j++) {
      const [a,b]=orders[Math.abs(j)].a;
      scattered+=span*(x*a+y*b)*sinc(l*half)*sinc(j*half)*sector(l-j,end)/Math.PI**2;
    }
  }
  near(exact.accepted.background,1-start/half);
  near(exact.accepted.interference,cross);
  near(exact.accepted.scattered,scattered);
}
const bright=run(fan);
check(bright.status==="computed");
near(bright.accepted_W_per_m.net*1e6,7.66885881,1e-7);
near(bright.accepted.total-bright.accepted.background,bright.accepted.net);
near(bright.upper.total+bright.substrate.total+bright.absorbed,1);
near(bright.upper.interference+bright.substrate.interference,-bright.extinct);
near(bright.upper.scattered+bright.substrate.scattered,
  bright.accepted.scattered+bright.missed_scattering);
const dark=run({...fan,beam:{...beam,inner_na:1,na:1.4}});
near(dark.accepted.background,0,0);
near(dark.accepted.total,dark.accepted.scattered,0);
near(dark.accepted_W_per_m.net*1e6,2.57279041,1e-7);
const reflected=run({...fan,polarization:"TE",
  beam:{...beam,side:"upper",focus_z_nm:-70,focus_x_nm:55}});
check(reflected.status==="computed"&&reflected.accepted.net<0);
near(reflected.diagnostics.errors.interference,0);

// Direct midpoint Fresnel power for an empty half-space.
let emptyPower=0;
for(let i=0;i<2000;i++) {
  const t=(i+.5)*half/2000,w=Math.cos(t),v=Math.sqrt(2.25-Math.sin(t)**2);
  emptyPower+=((2.25*w-v)/(2.25*w+v))**2/2000;
}
const empty=run({...fan,n:1});
near(empty.upper.total,emptyPower,2e-9);
near(empty.accepted.net,0);
check(run({...fan,order:5}).status==="unresolved");
check(run({...fan,panels:1,beam:{...beam,focus_x_nm:1500}}).status==="unresolved");
for (const change of [{collection:{}},{diameter_cells:4},{angle_deg:10},
    {beam:{...beam,illumination_na:1}},{beam:{...beam,incident_W_per_m:0}}]) {
  let rejected=false;
  try { run({...fan,...change}) } catch { rejected=true }
  check(rejected);
}
