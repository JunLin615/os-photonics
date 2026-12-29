'use strict';
const guideheat=require('../os_photonics/guideheat.cjs');
const guidebox=require('../os_photonics/guidebox.cjs');
const film=require('../os_photonics/film.cjs');
function check(v) { if (!v) throw Error('unexpected finite guide heat result'); }
function near(a,b,t=1e-10) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const p=[1,1,1,2,2,1,1,1], z=Array(8).fill(0), a=z.slice();
a[3]=0.05;
const input={source:'synthetic loss',wavelength_nm:1000,polarization:'TE',
  spacing_nm:100,dz_nm:50,index_grid:[p,p,p],k_grid:[z,a,z]};
const r=guideheat(input);

// Uniform transverse material separates the discrete first sine mode.
// Match the continuum film's transverse momentum to its exact stencil value.
const angle_deg=Math.asin(2*Math.sin(Math.PI/16)/(2*Math.PI*100/1000))*180/Math.PI;
function layer(polarization,N) {
  const row=n=>Array(8).fill(n);
  return guideheat({...input,polarization,dz_nm:300/N,
    index_grid:[row(1),...Array(N).fill(row(1.6)),row(1)],
    k_grid:[row(0),...Array(N).fill(row(0.1)),row(0)]});
}
function reference(polarization) {
  return film({wavelength_nm:1000,substrate_n:1,angle_deg,polarization:polarization==='TE'?'s':'p',
    layers:[{n:[1.6,0.1],thickness_nm:300}]});
}
for (const polarization of ['TE','TM']) {
  const spec={...input,polarization};
  const local=guideheat(spec);
  check(local.A>0);
  near(local.balance_error,0);
  near(local.A,local.heat_W_m[1][3]);
  near(local.A,local.heat_W_m3[1][3]*100*50*1e-18);
  const shifted=guideheat({...spec,side:'right'});
  near(shifted.A,local.A);
  const activeEdges=[0.2,0.05,0,0.1,0.15,0,0.2,0.05];
  const complex=guideheat({...spec,k_grid:[z,activeEdges,a,z],index_grid:[p,p,p,p]});
  near(complex.balance_error,0);
  complex.heat_W_m.forEach((row,j)=>row.forEach((v,i)=>{
    check(v>=0);
    if (![z,activeEdges,a,z][j][i]) near(v,0,1e-22);
  }));
  const lossless=guideheat({...spec,k_grid:[z,z,z]});
  const box=guidebox(spec);
  near(lossless.A,0);
  lossless.outgoing.forEach(([x,y],i)=>{
    near(x,box.S[i][0][0]);
    near(y,box.S[i][0][1]);
  });
  const exact=reference(polarization), coarse=layer(polarization,20), fine=layer(polarization,40);
  for (const key of ['R','T','A']) {
    check(Math.abs(fine[key]-exact[key])<Math.abs(coarse[key]-exact[key])/3.9);
    near(fine[key],exact[key],0.00022);
  }
  near(fine.balance_error,0);
}
for (const invalid of [{k_grid:[a,z,z]},{k_grid:[z,z,a]},
  {k_grid:[z,a.map(v=>-v),z]},{source:''},{k_grid:[z,z]}]) {
  let failed=false;
  try {guideheat({...input,...invalid});} catch {failed=true;}
  check(failed);
}

const exchange={incident_W:0.001,length_y_m:1e-4,reference_m:[0,0,0]};
for (const polarization of ['TE','TM']) {
  const run=side=>guideheat({...input,polarization,side,exchange}).exchange;
  const left=run('left'),right=run('right');
  const q=left.grid.generation_W_m3.filter(v=>v>0);
  const reversed=right.grid.generation_W_m3.filter(v=>v>0);
  check(q.length===4);
  q.forEach((v,i)=>near(v/reversed[(i+2)%4],1));
  if (polarization==='TM') check(q[0]>q[2] && q[0]>2*q[1]);
  else near(q[0]/q[1],1);
  near(left.residual_W,0,1e-13);
}
