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
