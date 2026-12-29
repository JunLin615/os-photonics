"use strict";
const run=require("../os_photonics/submie.cjs");
const interfacebody=require("../os_photonics/interfacebody.cjs");
const mie=require("../os_photonics/mie.cjs");
const sample={"task":"submie","wavelength_nm":532,"radius_nm":60,"n":[1.5,0.02],"height_nm":90,"substrate_n":1.5};
const calc=change=>run({...sample,...change});
function check(ok){if(!ok) throw Error("submie check failed")}
function near(a,b,tol=1e-8){if(!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b)}
const free=calc({substrate_n:1});
near(free.absorption_nm2,free.free.absorption_nm2);
near(free.scattering_nm2,free.free.scattering_nm2);
near(free.supercritical_nm2,0);
const r=calc({});
check(r.status==="computed");
near(r.absorption_nm2,486.482526,1e-6);
near(r.scattering_nm2,836.370877,1e-6);
near(r.absorption_by_mode_nm2.reduce((a,b)=>a+b),r.absorption_nm2);
near(r.balance_error_nm2,0);
check(Math.abs(r.single_pass.balance_error_nm2)>1);
near(calc({n:1.5}).absorption_nm2,0);
near(calc({n:1}).scattering_nm2,0);
const under=calc({order:4,height_nm:203,radius_nm:200});
check(under.status==="unresolved");
near(under.balance_error_nm2,0,1e-6);

// Reconstruct the Mie electric dipole response via the independently
// evaluated retarded Green tensor in interfacebody (no radiation term
// added here because the Mie coefficient includes it already).
const R=60,k=2*Math.PI/532,x=k*R,d=k*90;
const sphere={...sample,semiaxes_nm:[R,R,R]};
const point=interfacebody(sphere);
const [A,B]=mie(sample).terms[0].a;
const [g,h]=point.reflected_nm3_inv[1];
const weight=1.5/k**3;
const re=1+weight*(B*g+A*h),im=weight*(B*h-A*g);
const gain=(point.drive[1][0]**2+point.drive[1][1]**2)/(re*re+im*im);
near(r.electric_dipole.supercritical_nm2,4*Math.PI*k**4*weight**2*
  (A*A+B*B)*gain*point.rates[1].supercritical);
near(r.electric_dipole.absorption_nm2,6*Math.PI/k**2*(A-A*A-B*B)*gain);

// Static multipoles for a finite-contrast sphere with the same gap.
const slow={wavelength_nm:2*Math.PI*R/.0011};
const ref=interfacebody({...sphere,...slow,sphere_order:64}).sphere_static;
const farIR=calc({...slow,order:14,panels:6});
check(ref.status==="computed"&&farIR.status==="computed");
near(farIR.absorption_nm2/ref.absorption_nm2,1,2e-6);

// Independent Born volume transform at supercritical angles. Integrate
// in substrate cosine by midpoints after an endpoint substitution. The disk slices of the sphere have
// normalized Fourier transform 3(sin z-z cos z)/z³. Use its entire
// series with z² = 2 x²(1-i u) for the incident beam, conjugate for the
// reflected beam, where u is the evanescent decay constant divided by k.
const eta=1e-7,weak=calc({n:[1,eta]}),M=2.25,U=Math.sqrt(M-1),N=10000;
let supercritical=0;
for (let j=0;j<N;j++) {
  const z=(j+.5)/N,v=U*(1-z*z),u=Math.sqrt(U*U-v*v);
  let a=1,b=0,p=1,q=0;
  for (let l=1;l<=10;l++) {
    const c=-x*x/(l*(2*l+3));
    [p,q]=[c*(p+u*q),c*(q-u*p)];
    a+=p; b+=q;
  }
  const cr=-.2*Math.cos(2*d),ci=-.2*Math.sin(2*d);
  const F2=(a+cr*a+ci*b)**2+(b+ci*a-cr*b)**2;
  const transmission=4*v*v*(1/(u*u+v*v)+M*u*u/(M*M*u*u+v*v));
  supercritical+=F2*transmission*Math.exp(-2*d*u)*2*z*U/N;
}
supercritical*=Math.PI/k**2*(2*eta*x**3/3)**2;
near(weak.supercritical_nm2/supercritical,1,1e-6);
for (const bad of [{height_nm:R},{angle_deg:5},{substrate_n:.9},{order:15}]) {
  let rejected=false;
  try { calc(bad) } catch { rejected=true }
  check(rejected);
}


// Aperture in observation cosine vs the original host contour.
const full=calc({collection:{na:1.5}}),upper=calc({collection:{side:"upper",na:1}});
near(full.collection.ordinary_nm2,r.ordinary_nm2);
near(full.collection.supercritical_nm2,r.supercritical_nm2);
near(upper.collection.collected_nm2,r.upper_nm2);
near(full.collection.fraction+upper.collection.fraction,1);

// In equal media the electric dipole is a transverse radiator with
// S=1 and P=cos(theta) in the transported frame. The crossed circular
// analyzer takes a fraction (1-c)^3/16 of all radiated power.
for (const side of ["upper","substrate"]) {
  const c=.6;
  const dip=calc({substrate_n:1,order:8,collection:{
    side,na:.8,stokes:[1,0,0,1],analyzer:[0,0,-1]}}).electric_dipole;
  near(dip.collection.fraction,(4-3*c-c**3)/8);
  near(dip.collection.selected_nm2/dip.scattering_nm2,(1-c)**3/16);
}

const pupil={"inner_na":1.1,"na":1.4,"stokes":[1,1,0,0],"analyzer":[-1,0,0]};
const low=calc({collection:pupil}),high=calc({height_nm:140,collection:pupil});
for (const sample of [low,high]) {
  const a=sample.collection;
  check(a.status==="computed");
  near(a.collected_nm2,a.p_nm2+a.s_nm2);
  near(a.collected_nm2,a.supercritical_nm2);
  near(a.selected_nm2,(a.stokes_nm2[0]-a.stokes_nm2[1])/2);
}
check(high.scattering_nm2>low.scattering_nm2);
check(high.collection.collected_nm2<low.collection.collected_nm2);
near(low.collection.selected_nm2,14.61359474);

// Divide the annular power by all ordinary transmission to cancel
// dipole dressing. The remaining ratio is a positive weighted mean of
// exp(-2k Δh sqrt(q²-1)) and lies between the two edge values.
const ratio=row=>row.electric_dipole.collection.collected_nm2/row.electric_dipole.ordinary_nm2;
const attenuation=ratio(high)/ratio(low);
const decay=q=>Math.exp(-2*k*50*Math.sqrt(q*q-1));
check(attenuation>decay(pupil.na)&&attenuation<decay(pupil.inner_na));

// Independent interfaceimage transport samples polarization in azimuth.
// An orthogonal y input with x analyzer is equivalent by symmetry.
const image=require("../os_photonics/interfaceimage.cjs")({
  body:sphere,source:"synthetic",na:1.4,inner_na:1.1,analyzer:[[1,0],[0,0]],
  magnification:20,x_m:[0,1e-7],y_m:[0,1e-7],irradiance_W_m2:1});
const dyn=low.electric_dipole.collection;
near(image.selected_nm2/image.collected_nm2,dyn.selected_nm2/dyn.collected_nm2);
for (const collection of [{na:1.6},{na:.5,inner_na:.5},{na:.5,stokes:[1,0,0,2]},
  {na:.6,analyzer:[1,1,0]},{na:1.1,side:"upper"}]) {
  let bad=false;
  try {calc({collection})} catch {bad=true}
  check(bad);
}
