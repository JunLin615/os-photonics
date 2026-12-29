"use strict";
const run=require("../os_photonics/coatedsphere.cjs");
const mie=require("../os_photonics/mie.cjs");
const voxel=require("../os_photonics/voxeliter.cjs");
const example={"task":"coatedsphere","wavelength_nm":532,"radius_nm":60,"core_radius_nm":32,"core_n":[1.7,0.03],"shell_n":[1.3,0.01],"angles_deg":[0,90,180]};
function near(x,y,tol=1e-10) {
  if (!(Math.abs(x-y)<=tol)) throw Error(x+" vs "+y);
}
function check(ok) { if (!ok) throw Error("coated sphere check failed"); }

// Equal materials remove the internal interface. A shell matching the host
// instead leaves only the core. Compare complex polarization amplitudes.
for (const host of [1,1.25]) for (const whole of [true,false]) {
  const q={...example,background_n:host,shell_n:whole?example.core_n:host};
  const ref=mie({...q,n:q.core_n,radius_nm:whole?q.radius_nm:q.core_radius_nm});
  const out=run(q);
  for (const key of ["scattering_nm2","absorption_nm2","extinction_nm2"])
    near(out[key],ref[key],1e-8);
  for (const [j,row] of ref.angular.entries()) for (const key of ["S1","S2"])
    row[key].forEach((x,k)=>near(out.angular[j][key][k],x));
  if (!whole) near(out.shell_absorption_nm2,0,1e-9);
}
const lossless=run({...example,core_n:1.7,shell_n:1.3});
near(lossless.absorption_nm2,0);
near(lossless.extinction_nm2,lossless.scattering_nm2);
near(run({...example,core_n:1.7}).core_absorption_nm2,0);
near(run({...example,shell_n:1.3}).shell_absorption_nm2,0);
const full=run(example);
near(full.balance_error_nm2,0);
near(full.absorption_nm2,run({...example,max_order:14}).absorption_nm2);
check(run({...example,max_order:1}).warnings.includes("check_order_truncation"));

// Electrostatic potentials in air. Integrate the uniform core field,
// shell uniform field and dipole field. Their angular cross term vanishes.
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],s)=>[s*a,s*b];
const norm=([a,b])=>a*a+b*b;
const c=mul(example.core_n,example.core_n), s=mul(example.shell_n,example.shell_n);
const f=(example.core_radius_nm/example.radius_nm)**3;
const A=add(c,scale(s,2)), B=add(c,scale(s,-1));
const D=add(mul(add(s,[2,0]),A),scale(mul(add(s,[-1,0]),B),2*f));
const numerator=add(mul(add(s,[-1,0]),A),scale(mul(add(scale(s,2),[1,0]),B),f));
const small=run({...example,wavelength_nm:1e6});
const k=2*Math.PI/1e6, R=example.radius_nm, volume=4*Math.PI*R**3/3;
const coreAbs=k*volume*f*c[1]*81*norm(s)/norm(D);
const shellAbs=k*volume*(1-f)*s[1]*9*(norm(A)+2*f*norm(B))/norm(D);
const rayleigh=8*Math.PI/3*k**4*R**6*norm(numerator)/norm(D);
near(small.core_absorption_nm2/coreAbs,1,1e-6);
near(small.shell_absorption_nm2/shellAbs,1,1e-6);
near(small.scattering_nm2/rayleigh,1,1e-6);

function trial(d) {
  const {radius_nm:R,core_radius_nm:r,wavelength_nm:w,core_n,shell_n}=example;
  const cells=[];
  for (let i=0;i<d;i++) for (let j=0;j<d;j++) for (let k=0;k<d;k++) {
    const ijk=[i,j,k], t=ijk.reduce((s,v)=>s+(2*v+1-d)**2,0);
    if (t<=d*d) cells.push({ijk,n:t<=(d*r/R)**2?core_n:shell_n});
  }
  const fraction=cells.filter(c=>c.n===core_n).length/cells.length;
  const pitch_nm=R*Math.cbrt(4*Math.PI/(3*cells.length));
  const device={wavelength_nm:w,pitch_nm,cells,origin_nm:Array(3).fill(-pitch_nm*(d-1)/2),
    polar_nodes:8,azimuth_nodes:16};
  const result=voxel(device);
  if (result.status!=="converged") throw Error(result.status);
  // Forward x amplitude in the incident x polarization, S2 = -i k F_x.
  const k=2*Math.PI/w;
  let re=0,im=0,coreLoss=0,shellLoss=0;
  result.moments.forEach((m,i)=>{
    const [a,b]=m.moment_nm3[0], phase=k*m.center_nm[2];
    re+=k**3*(b*Math.cos(phase)-a*Math.sin(phase));
    im-=k**3*(a*Math.cos(phase)+b*Math.sin(phase));
    if (cells[i].n===core_n) coreLoss+=m.absorption_nm2;
    else shellLoss+=m.absorption_nm2;
  });
  const exact=run(example);
  const equivalent=run({...example,core_radius_nm:R*Math.cbrt(fraction)});
  const quantities=r=>[r.scattering_nm2,r.core_absorption_nm2,r.shell_absorption_nm2];
  const actual=[result.scattering_nm2,coreLoss,shellLoss];
  const bias=quantities(exact).map((v,i)=>quantities(equivalent)[i]-v);
  const remainder=quantities(equivalent).map((v,i)=>actual[i]-v);
  const forward=Math.hypot(re-equivalent.angular[0].S2[0],im-equivalent.angular[0].S2[1]);
  return {d,count:cells.length,fraction,actual,bias,remainder,forward,
    balance_nm2:result.balance_error_nm2};
}

// Equivalent concentric sphere isolates the effect of the represented
// core fraction. Remaining error includes both staircase and dipole errors.
const coarse=trial(4), finer=trial(5);
check(coarse.bias[0]>80 && finer.bias[0]<-50);
for (const row of [coarse,finer]) {
  near(row.balance_nm2,0,1e-6);
  check(Math.abs(row.remainder[0])<2.1 && Math.abs(row.remainder[1])<6);
  check(Math.abs(row.remainder[2])<1.1 && row.forward<.001);
}
for (const changes of [{core_radius_nm:60},{shell_n:[1,-.01]},{max_order:0},{core_n:50}]) {
  let rejected=false;
  try { run({...example,...changes}); } catch { rejected=true; }
  check(rejected);
}
if (typeof process!=="undefined"&&process.argv.includes("--table"))
  console.log(JSON.stringify([coarse,finer,trial(6)]));
