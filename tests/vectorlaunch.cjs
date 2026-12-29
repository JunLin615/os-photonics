'use strict';
const vectorlaunch=require('../os_photonics/vectorlaunch.cjs');
const vectorchannel=require('../os_photonics/vectorchannel.cjs');
const focus=require('../os_photonics/focus.cjs');
function check(ok) { if (!ok) throw Error('unexpected launch'); }
function near(x,y,t=1e-9) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const input={wavelength_nm:1000,spacing_nm:250,source:'synthetic focus',
  index_grid:Array.from({length:4},()=>Array(6).fill(1.5)),
  focus:{na:0.3,focal_length_nm:10000,ex:[Array(8).fill([0,0])],ey:[Array(8).fill([1,0])]}};
const r=vectorlaunch(input);

const grid=(nx,ny,f)=>Array.from({length:ny},(_,j)=>Array.from({length:nx},(_,i)=>f(i,j)));
const {focus:pupil,...guide}=input;

// Independent TE10 field with a=1 and b=i/2. At fixed impedance
// the isolated scalar signed field overlap recovers the electric sum.
const Y=Math.sqrt(1.5**2-(2*Math.sin(Math.PI/12)/(Math.PI/2))**2)/376.730313668;
const shape=i=>2*Math.sin(Math.PI*i/6)/(250e-9*Math.sqrt(6*4*Y));
const fields={Ex_V_m:grid(6,5,()=>[0,0]),Hy_A_m:grid(6,5,()=>[0,0]),
  Ey_V_m:grid(7,4,i=>[shape(i),shape(i)/2]),
  Hx_A_m:grid(7,4,i=>[-Y*shape(i),Y*shape(i)/2])};
const both=vectorlaunch({...guide,fields});
near(both.forward_W,1);
near(both.backward_W,0.25);
near(both.input_net_W,0.75);
near(both.residual_E_fraction,0);
near(both.residual_H_fraction,0);
const m=both.modes[0];
near(Math.abs(m.forward[0]),1);
near(m.backward[1]/m.forward[0],0.5);
const scalar=fields.Ey_V_m.flat().reduce((s,[x],i)=>s+x*shape(i%7),0)*Y*(250e-9)**2/2;
near(Math.abs(m.forward[0]+m.backward[0]),scalar);

const standing=vectorlaunch({...guide,fields:{...fields,Hx_A_m:grid(7,4,()=>[0,0])}});
near(standing.forward_W,standing.backward_W);
near(standing.input_net_W,0);
check(standing.residual_H_fraction===null);

// Excluded order remains in residual power, then is recovered.
const mode2=vectorchannel({...guide,count:2}).modes[1].fields;
const truncated=vectorlaunch({...guide,fields:mode2});
near(truncated.residual_net_W,1);
near(truncated.forward_W,0);
const full=vectorlaunch({...guide,count:2,fields:mode2});
near(full.modes[1].forward_W,1);
near(full.backward_W,0);
near(full.residual_net_W,0);

// Request focus independently on each family of edge locations.
function sample(nx,ny,dx,dy) {
  const points_nm=grid(nx,ny,(i,j)=>[(i-3+dx)*250,(j-2+dy)*250,0]).flat();
  const s=focus({...pupil,wavelength_nm:1000,points_nm}).samples;
  return grid(nx,ny,(i,j)=>s[j*nx+i]);
}
const x=sample(6,5,0.5,0), y=sample(7,4,0,0.5);
const direct=vectorlaunch({...guide,fields:{
  Ex_V_m:x.map(row=>row.map(p=>p.e_v_m[0])),Hy_A_m:x.map(row=>row.map(p=>p.h_a_m[1])),
  Ey_V_m:y.map(row=>row.map(p=>p.e_v_m[1])),Hx_A_m:y.map(row=>row.map(p=>p.h_a_m[0]))}});
near(direct.forward_W/r.forward_W,1);
near(direct.input_net_W/r.input_net_W,1);
near(r.balance_error_W/r.input_net_W,0);
check(r.residual_E_fraction>0 && r.residual_H_fraction>0);
for (const bad of [guide,{...guide,fields:{...fields,Hy_A_m:undefined}},
    {...input,fields},{...input,focus:{...pupil,wavelength_nm:600}}]) {
  let failed=false;
  try {vectorlaunch(bad);} catch {failed=true;}
  check(failed);
}

const remainder=vectorlaunch({...guide,fields:truncated.residual_fields});
near(remainder.forward_W,0);
near(remainder.backward_W,0);
near(remainder.input_net_W,truncated.residual_net_W);
