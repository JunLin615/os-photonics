'use strict';
const vectorchannel=require('../os_photonics/vectorchannel.cjs');
function check(ok) { if (!ok) throw Error('unexpected vector result'); }
function near(x,y,t=1e-9) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const grid=(x,y,f)=>Array.from({length:y},(_,j)=>Array.from({length:x},(_,i)=>f(i,j)));

// Uniform rectangular PEC guide. TE10 and TE01 are nondegenerate.
// The discrete eigenvalues follow the edge-grid sine dispersion.
const uniform={wavelength_nm:1000,spacing_nm:250,index_grid:grid(7,5,()=>1.5),count:2};
const box=vectorchannel(uniform);
check(box.modes.length===2);
for (const [i,n] of [7,5].entries()) {
  const exact=1.5**2-(1000/(2*n*250))**2;
  const v=box.modes[i], refined=box.mesh.modes[i];
  near(v.n_eff**2,1.5**2-(2*Math.sin(Math.PI/(2*n))/(Math.PI/2))**2);
  check(Math.abs(refined.n_eff**2-exact)<Math.abs(v.n_eff**2-exact)/3.8);
  near(v.power_W,1);
  check(v.divergence_E<1e-10 && v.divergence_H<1e-10 && v.curl_residual<1e-8);
}
const peak=g=>Math.max(...g.flat(2).map(Math.abs));
check(peak(box.modes[0].fields.Ex_V_m)<1e-6*peak(box.modes[0].fields.Ey_V_m));

// y-independent slab Ey obeys a scalar three-point recurrence from
// one wall to the other, with tangential epsilon averaged at the edges.
const profile=[1.45,1.45,2,2,2,1.45,1.45];
const slab=vectorchannel({...uniform,count:1,index_grid:grid(7,5,i=>profile[i])});
let prev=0,u=1;
for (let i=1;i<profile.length;i++) {
  const eps=(profile[i-1]**2+profile[i]**2)/2;
  [prev,u]=[u,(2+(Math.PI/2)**2*(slab.modes[0].n_eff**2-eps))*u-prev];
}
near(u,0,1e-5);

// Hybrid mode, all six components, transverse power and dual-cell Gauss law.
const input={wavelength_nm:1000,spacing_nm:250,
  index_grid:Array.from({length:5},(_,j)=>Array.from({length:7},(_,i)=>
    j===2 && Math.abs(i-3)<2 ? 2 : 1.45))};
const r=vectorchannel(input);

const m=r.modes[0], f=m.fields;
check(r.mesh.modes.length && r.window.modes.length);
check(Object.values(f).every(g=>peak(g)>0));
const inner=(x,y)=>x.flat().reduce((s,[a],i)=>s+a*y.flat()[i][0],0);
near((inner(f.Ex_V_m,f.Hy_A_m)-inner(f.Ey_V_m,f.Hx_A_m))*0.5*(250e-9)**2,1);
const g=input.index_grid;
for (let j=1;j<5;j++) for (let i=1;i<7;i++) {
  const a=g[j-1][i-1]**2,b=g[j-1][i]**2,c=g[j][i-1]**2,d=g[j][i]**2;
  const div=((b+d)*f.Ex_V_m[j][i][0]-(a+c)*f.Ex_V_m[j][i-1][0]+
    (c+d)*f.Ey_V_m[j][i][0]-(a+b)*f.Ey_V_m[j-1][i][0])/2;
  near((div-m.beta_rad_m*250e-9*(a+b+c+d)/4*f.Ez_V_m[j][i][1])/peak(f.Ey_V_m),0);
}
const below=vectorchannel({...uniform,count:1,spacing_nm:20});
check(!below.modes.length && below.diagnostics[0].status==='below_or_near_cutoff');
const stalled=vectorchannel({...input,max_iterations:1});
check(!stalled.modes.length && stalled.diagnostics[0].status==='unconverged');
