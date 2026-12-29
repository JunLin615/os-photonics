'use strict';
const solve=require('../os_photonics/pupilheat.cjs');
const tau=2*Math.PI;
function near(a,b,tol=2e-10) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((x,i)=>near(a[i],x,tol));
  } else if (!Number.isFinite(a) || Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
const layer={n:[1,0.3],thickness_nm:80};
const device={wavelength_nm:600,dx_nm:200,dy_nm:400,
  ex:[[[1,0]]],ey:[[[0,0]]],substrate_n:layer.n,layers:[layer]};
const base={device,source:'synthetic',origin_m:[0,0,0],axes_bench:[[0,1,0],[-1,0,0],[0,0,1]]};

// No backward wave inside a coating matched to the absorbing half-space.
const uniform=solve({...base,subdivisions:2});
const beer=4/(4+0.3**2)*(1-Math.exp(-2*tau*0.3*80/600));
near(uniform.heat.total_W/uniform.input_power_w,beer);
near(uniform.heat.power_W.map(v=>v/uniform.heat.total_W),[0.25,0.25,0.25,0.25]);
near(uniform.heat.points_m[0],[1e-7,-5e-8,0],1e-20);
near(uniform.centroid_m,[0,0,0],1e-20);
if (uniform.heat.frame!=='bench' || uniform.heat.source!=='synthetic') throw Error('invalid export');

// Equal TE orders at ±kx have identical depth profiles. Integrated
// lateral absorption is proportional to 1+cos(2kx*x) with a sinc average.
const pair={...device,substrate_n:1.45,
  ex:[Array.from({length:5},()=>[0,0])],
  ey:[Array.from({length:5},(_,i)=>[2*Math.cos(tau*i/5),0])]};
const fringes=solve({...base,device:pair});
const envelope=Math.sin(tau/5)/(tau/5);
near(fringes.heat.power_W.map(v=>v/fringes.heat.total_W),
  Array.from({length:5},(_,i)=>(1+envelope*Math.cos(2*tau*i/5))/5));
const fine=solve({...base,device:pair,subdivisions:3});
near(fine.heat.total_W/fringes.heat.total_W,1);
for (let i=0;i<5;i++) {
  const cell=fine.heat.power_W.reduce((sum,p,j)=>sum+(Math.floor((j%15)/3)===i?p:0),0);
  near(cell/fringes.heat.power_W[i],1);
}

// Mixed TM/TE modes, lossless spacer, standing waves and opaque exit.
const mixed=solve({...base,device:{...pair,
  ex:[Array.from({length:5},(_,i)=>[1,Math.sin(tau*i/5)])],
  layers:[layer,{n:1.7,thickness_nm:130},{n:[2,0.7],thickness_nm:1e6}]}});
near(mixed.layer_power_W.map(x=>x/mixed.input_power_w),mixed.layer_A);
near(mixed.layer_power_W[1],0,0);
const clear=solve({...base,device:{...device,layers:[{n:1.5,thickness_nm:300}]}});
if (clear.heat.total_W!==0 || clear.centroid_m!==null) throw Error('lossless heat');

for (const invalid of [{source:''},{axes_bench:[[1,0,0],[0,1,0],[0,0,-1]]},{subdivisions:0}]) {
  let threw=false;
  try { solve({...base,...invalid}); } catch { threw=true; }
  if (!threw) throw Error('accepted invalid input');
}

// Two-dimensional complex input, off-axis rotated bases and two losses.
const field=a=>Array.from({length:4},(_,j)=>Array.from({length:5},(_,i)=>
  [Math.sin(a*i+j),Math.cos(a*j+i)]));
const twoD=solve({...base,device:{wavelength_nm:532,dx_nm:550,dy_nm:560,
  ex:field(1),ey:field(2),substrate_n:1.5,
  layers:[{n:[2,0.12],thickness_nm:150},{n:[1.4,0.06],thickness_nm:60}]}});
near(twoD.layer_error_W.map(v=>v/twoD.input_power_w),[0,0]);
