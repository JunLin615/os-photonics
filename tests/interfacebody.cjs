"use strict";
const run=require("../os_photonics/interfacebody.cjs");
const sample={"task":"interfacebody","semiaxes_nm":[12,8,6],"n":[1.55,0.02],"wavelength_nm":800,"substrate_n":1.5,"height_nm":40,"angle_deg":30,"polarization":"p"};
const solve=change=>run({...sample,...change});
function check(x) {if (!x) throw Error("interfacebody check failed")}
function near(a,b,tol=1e-11) { if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b) }

const matched=solve({substrate_n:1,angle_deg:0});
const k=2*Math.PI/sample.wavelength_nm;
const [a,b]=matched.target.channels[0].moment_nm3;
const r=2*k**3/3,D=(1+r*b)**2+(r*a)**2;
near(matched.supercritical_nm2,0);
near(matched.scattering_nm2,matched.target.channels[0].scattering_nm2/D);
near(matched.absorption_nm2,matched.target.channels[0].absorption_nm2/D);
near(matched.upper_nm2,matched.lower_nm2);

const test=solve({});
check(test.status==="computed");
near(test.balance_error_nm2,0);
near(test.supercritical_nm2,.00070443106259);
for (const channel of test.rates) near(channel.rate_error,0);
const transparent=solve({n:1.55,polarization:"s"});
near(transparent.absorption_nm2,0);
near(transparent.work_nm2,transparent.scattering_nm2);
const vanished=solve({n:1});
near(vanished.work_nm2+vanished.scattering_nm2,0);

// A static tangential image is reversed, a normal image is parallel.
// The dipole field evaluated back at its source gives a 1:2 ratio.
const slow=solve({wavelength_nm:8e6});
const image=(1.5**2-1)/(1.5**2+1)/80**3;
near(slow.reflected_nm3_inv[0][0]/image,1,1e-8);
near(slow.reflected_nm3_inv[2][0]/image,2,1e-8);
check(test.reflected_nm3_inv[2][0]>2.4*image);

// Independent reciprocal illumination from the substrate. Use a uniform
// midpoint grid in substrate cos(theta), with no Sommerfeld variables.
const m=1.5,N=50000,xy=[0,0],z=[0,0];
for (let j=0;j<N;j++) {
  const c=(j+.5)/N, q2=m*m*(1-c*c),v=m*c;
  const u=Math.sqrt(Math.abs(1-q2)),b=q2>1?1:0;
  const ts2=4*v*v/(b?v*v+u*u:(v+u)**2);
  const tp2=4*m*m*v*v/(b?v*v+(m*m*u)**2:(v+m*m*u)**2);
  const weight=m/N*(b?Math.exp(-2*k*sample.height_nm*u):1);
  xy[b]+=weight*(ts2+u*u*tp2)/4;
  z[b]+=weight*q2*tp2/2;
}
for (const [i,values] of [[0,xy],[2,z]]) {
  near(test.rates[i].lower+test.rates[i].supercritical,values[0]+values[1],1e-6);
  near(test.rates[i].supercritical,values[1],5e-5);
}
const distant=solve({height_nm:3600,panels:1});
check(distant.status==="quadrature_unresolved");
near(distant.balance_error_nm2,0);
check(solve({height_nm:3600}).status==="computed");
let rejected=false;
try {solve({height_nm:6})} catch {rejected=true}
check(rejected);


// Finite-size electrostatic reference. A nearly conducting isolated
// neutral sphere has a Kelvin solution using displaced charges and
// dipoles only. At each step reflect in the substrate then invert in
// the sphere. Keep a compensating charge at its center.
const sphere={"task":"interfacebody","semiaxes_nm":[10,10,10],"height_nm":10.5,"n":[2.5,0.05],"substrate_n":2,"wavelength_nm":4000,"angle_deg":45,"polarization":"p","sphere_order":96};
const model=change=>run({...sphere,...change}).sphere_static;
const conductor=model({n:1e4,height_nm:13,wavelength_nm:1e8});
check(conductor.status==="computed");
let T=1,P=1,b0=1,z0=0,charges=[{p:1,t:0,q:0}];
for (let j=0;j<32;j++) {
  z0=1/(2.6-z0);
  b0*=.6*z0**3;
  T+=b0;
  let center=0;
  charges=charges.map(({p,t,q})=>{
    const u=1/(2.6-t),dip=.6*p*u**3,charge=.6*u*(q-u*p);
    center-=charge;
    P+=dip-u*charge;
    return {p:dip,t:u,q:charge};
  });
  charges.push({p:0,t:0,q:center});
}
near(conductor.tangent.alpha_nm3[0]/1000,T,4e-8);
near(conductor.normal.alpha_nm3[0]/1000,P,4e-8);
near(conductor.absorption_nm2,0);

const staticSphere=model({});
check(staticSphere.status==="computed");
near(staticSphere.absorption_nm2/staticSphere.dipole_absorption_nm2,1.0184545293);
for (const axis of ["tangent","normal"]) {
  const full=staticSphere[axis];
  near(full.work_error_nm2,0);
  near(full.pole_residual,0);
  check(full.absorption_by_order_nm2[1]>0);
  const free=model({substrate_n:1})[axis];
  near(free.absorption_nm2,free.dipole.absorption_nm2);
  near(free.absorption_by_order_nm2[1],0);
}
const refined=model({sphere_order:128});
near(refined.normal.inside_pole[0],staticSphere.normal.inside_pole[0]);
const contact=model({height_nm:10.01});
check(contact.status==="unresolved"&&contact.normal.order_change.pole>1e-4);
check(contact.normal.order_change.moment<1e-9);
const limit=run({...sphere,wavelength_nm:8e6});
near(limit.absorption_nm2/limit.sphere_static.dipole_absorption_nm2,1,1e-9);
for (const change of [{semiaxes_nm:[10,9,10]},{sphere_order:3},{n:[1,2]}]) {
  let invalid=false;
  try {model(change)} catch {invalid=true}
  check(invalid);
}
