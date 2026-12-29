'use strict';
const fiberport=require('../os_photonics/fiberport.cjs');
const fiberhe=require('../os_photonics/fiberhe.cjs');
const focus=require('../os_photonics/focus.cjs');
function check(ok) { if (!ok) throw Error('unexpected HE11 projection'); }
function near(x,y,t=1e-8) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const grid=x=>Array.from({length:8},()=>Array(12).fill([x,0]));
const input={wavelength_nm:1550,n_core:1.8,n_clad:1,radius_nm:350,
  focus:{na:0.9,n:1,focal_length_nm:10000,ex:grid(1),ey:grid(0)}};
const r=fiberport(input);

check(r.forward_to_pupil>0.77 && r.backward_to_pupil>0.02);
near(r.fine.forward[1][1],0,1e-18);

// Disk quadrature independent of the Bessel transform, split at the core.
const points_nm=[],weights=[];
for (let panel=0;panel<14;panel++) for (const [x,w] of [
  [0.8611363115940526,0.34785484513745385],[0.3399810435848563,0.6521451548625461]
]) for (const sign of [-1,1]) {
  const r=350*(panel+(1+sign*x)/2);
  for (let j=0;j<32;j++) {
    const phi=2*Math.PI*j/32;
    points_nm.push([r*Math.cos(phi),r*Math.sin(phi)]);
    weights.push(175*w*r*2*Math.PI/32);
  }
}
const mx=fiberhe({...input,points_nm}),my=fiberhe({...input,points_nm,polarization_rad:Math.PI/2});
const source='synthetic mixed-direction trace';
const samples=mx.fields.map((f,i)=>{
  function mix(key,s) {
    return f[key].map(([x],j)=>[x,s*0.4*my.fields[i][key][j][0]]);
  }
  return {point_nm:f.point_nm,weight_nm2:weights[i],E_V_m:mix('E_V_m',1),H_A_m:mix('H_A_m',-1)};
});
const p=fiberport({...input,source,focus:undefined,samples});
near(p.forward[0][0],1,1e-5);
near(p.backward[1][1],0.4,1e-5);
near(p.forward[1][1],0,1e-6);
near(p.backward[0][0],0,1e-6);
near(p.input_net_W,0.84,1e-5);

// Same rays in direct space and analytic Hankel space. Includes
// displacement, complex cross-polarization and longitudinal fields.
const center_nm=[130,210,-180];
const beam={...input.focus,ex:Array(3).fill(grid(1)[0]),
  ey:Array(3).fill(grid(0)[0].map((_,i)=>[0,Math.sin(i*Math.PI/3)]))};
const direct=focus({...beam,wavelength_nm:1550,
  points_nm:points_nm.map(([x,y])=>[x+130,y+210,-180])});
const plane=direct.samples.map((f,i)=>({point_nm:points_nm[i],weight_nm2:weights[i],
  E_V_m:f.e_v_m,H_A_m:f.h_a_m}));
const mapped=fiberport({...input,source,focus:undefined,samples:plane});
const spectra=fiberport({...input,focus:beam,center_nm});
for (const name of ['forward','backward']) for (let j=0;j<2;j++) for (let l=0;l<2;l++)
  near(mapped[name][j][l]/Math.sqrt(spectra.pupil_W),spectra.coarse[name][j][l]/Math.sqrt(spectra.pupil_W),2e-5);
for (const bad of [{samples},{focus:undefined,samples:[{...samples[0],H_A_m:undefined}],source}]) {
  let failed=false;
  try {fiberport({...input,...bad});} catch {failed=true;}
  check(failed);
}
