'use strict';

const portdelay = require('../os_photonics/portdelay.cjs');
function near(x,y,tol=1e-8) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected delay status');
}
const zero = [0,0];
const add = ([a,b],[c,d]) => [a+c,b+d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const phase = p => [Math.cos(p),Math.sin(p)];
const wc = 2*Math.PI*299.792458;
const input = {source:'synthetic',channels:['L','R'],reference_planes_nm:[0,1000]};
function paths(step) {
  const samples = [-2,-1,0,1,2].map(j => {
    const wavelength_nm = 1000+j*step;
    const t = phase(2*Math.PI*1000/wavelength_nm);
    return {wavelength_nm,S:[[zero,t],[t,zero]]};
  });
  return {...input,samples};
}
const path = portdelay(paths(1)).centers[0];
near(path.proper_delays_fs[0],1000/299.792458);
near(path.proper_delays_fs[1],1000/299.792458);
check(path.antihermitian_fs<1e-9);
check(portdelay(paths(0.5)).centers[0].step_delta_fs<path.step_delta_fs/3);

// Reciprocal interferometer S = U diag(exp(i omega tau)) U^T,
// U = [[cos a, i sin a],[i sin a,cos a]]. The delay eigenvalues
// are the two arm delays even for a non-real eigenbasis.
const c = Math.cos(0.37), s = Math.sin(0.37);
const samples = [999.7,999.9,1000,1000.08,1000.25].map(wavelength_nm => {
  const w = wc/wavelength_nm;
  const a = phase(4*w), b = phase(12*w);
  const off = mul([0,c*s],add(a,b));
  return {wavelength_nm,S:[
    [add(mul([c*c,0],a),mul([-s*s,0],b)),off],
    [off,add(mul([-s*s,0],a),mul([c*c,0],b))]
  ]};
});
const mixed = portdelay({...input,samples}).centers[0];
near(mixed.proper_delays_fs[0],4);
near(mixed.proper_delays_fs[1],12);
near(mixed.Q_fs[0][1][1],-8*c*s);
mixed.incident_eigenchannels.forEach((v,k) => {
  near(v.reduce((sum,z) => sum+Math.hypot(...z)**2,0),1);
  mixed.Q_fs.forEach((row,i) => {
    const value = row.reduce((z,entry,j) => add(z,mul(entry,v[j])),zero);
    near(value[0],v[i][0]*mixed.proper_delays_fs[k]);
    near(value[1],v[i][1]*mixed.proper_delays_fs[k]);
  });
});

// A lossy endpoint contaminates the entire stencil even if center is unitary.
const bad = paths(1);
bad.samples[0].S = [[zero,[0.7,0]],[[0.7,0],zero]];
const refused = portdelay(bad).centers[0];
check(refused.status==='nonunitary' && refused.proper_delays_fs===null &&
  refused.Q_fs===null && refused.incident_eigenchannels===null);
check(refused.antihermitian_fs>1);
const coarse = paths(1);
coarse.samples[1].S = [[zero,[-1,0]],[[-1,0],zero]];
check(portdelay(coarse).centers[0].status==='large_frequency_step');
for (const override of [{channels:['R','L']},{reference_planes_nm:[30,1000]},{wavelength_nm:998}]) {
  const wrong = paths(1);
  Object.assign(wrong.samples[1],override);
  let failed = false;
  try { portdelay(wrong); } catch(e) { failed=e instanceof RangeError; }
  check(failed);
}

// Exactly one extra turn per spectral step. Differencing the shifted
// table gives almost zero, while the known lead adds 1 mm / c.
const portdata=require('../os_photonics/portdata.cjs');
const alias=[-2,-1,0,1,2].map(j=>{
  const wavelength_nm=1/(0.001-j*1e-6),k=2*Math.PI*1e9/wavelength_nm;
  return {wavelength_nm,beta_rad_m:[k,k],S:[[zero,[1,0]],[[1,0],zero]]};
});
const plane_shift={target_planes_nm:[0,1001000],outward_sign:[-1,1],
  propagation_source:'synthetic vacuum leads',group_index:[1,1]};
const lead=portdelay({...input,samples:alias,plane_shift}).centers[0].shifted;
near(lead.proper_delays_fs[0],1e6/299.792458);
near(lead.proper_delays_fs[1],1e6/299.792458);
const wrapped=portdata({...input,...plane_shift,samples:alias});
near(portdelay(wrapped).centers[0].proper_delays_fs[0],0,1e-6);

// Mixed ports require S† T S as well as T. Compare against directly
// differentiating densely resolved, rephased data including de-embedding.
const rows=samples.map(row=>({...row,beta_rad_m:[1.1,1.8].map(n=>n*2*Math.PI*1e9/row.wavelength_nm)}));
const shift={...plane_shift,target_planes_nm:[250,2000],group_index:[1.1,1.8],
  group_index_error:[0.01,0.02],extension_error_nm:[2,3]};
const actual=portdelay({...input,samples:rows,plane_shift:shift}).centers[0].shifted;
const direct=portdelay(portdata({...input,...shift,samples:rows})).centers[0];
for (let i=0;i<2;i++) for (let j=0;j<2;j++) for (let k=0;k<2;k++)
  near(actual.Q_fs[i][j][k],direct.Q_fs[i][j][k],1e-7);
near(actual.lead_delay_fs[0],-250*1.1/299.792458);
near(actual.lead_intervals_fs[0][0],-252*1.11/299.792458);
near(actual.lead_intervals_fs[0][1],-248*1.09/299.792458);
for (const a of [-1,1]) for (const b of [-1,1]) {
  const moved={...shift,target_planes_nm:[250+2*a,2000+3*b],
    group_index:[1.1+0.01*a,1.8+0.02*b]};
  const values=portdelay({...input,samples:rows,plane_shift:moved}).centers[0].shifted.proper_delays_fs;
  values.forEach((x,j)=>{
    const [lo,hi]=actual.proper_delay_intervals_fs[j];
    check(x>=lo-1e-9&&x<=hi+1e-9);
  });
}
// A constant gauge change at the center affects eigenchannels only.
// Frequency-dependent alignment can change the inferred delays.
const changed=portdelay({...input,samples:rows,plane_shift:{...shift,beta_error_rad_m:[1e5,1e6]}})
  .centers[0].shifted;
near(changed.proper_delay_intervals_fs[0][0],actual.proper_delay_intervals_fs[0][0]);
const tagged=rows.map(row=>({...row,error_source:'synthetic phase bounds',
  phase_only_error:row.S.map(r=>r.map(z=>Math.hypot(...z)*2e-5))}));
const perturbed=rows.map((row,i)=>({...row,S:row.S.map(r=>r.map(z=>mul(z,phase(i%2?1e-5:-2e-5))))}));
const bound=portdelay({...input,samples:tagged,plane_shift:shift}).centers[0];
const changedPhase=portdelay({...input,samples:perturbed,plane_shift:shift}).centers[0];
for (let j=0;j<2;j++) {
  const diff=Math.abs(bound.proper_delays_fs[j]-changedPhase.proper_delays_fs[j]);
  check(diff>1e-5&&diff<=bound.alignment_error_fs);
  const d=Math.abs(bound.shifted.proper_delays_fs[j]-changedPhase.shifted.proper_delays_fs[j]);
  check(d<=bound.shifted.alignment_error_fs);
}
check(portdelay({...bad,plane_shift:{...shift,beta_rad_m:[1,1]}}).centers[0].shifted===null);
for (const wrong of [{...shift,alpha_power_m_inv:[1,0]},{...shift,group_index:[1]},
  {...shift,extension_error_nm:[-1,1]},{...shift,propagation_source:''}]) {
  let failed=false;
  try {portdelay({...input,samples:rows,plane_shift:wrong});} catch {failed=true;}
  check(failed);
}

// Align independent time-reversed bases before differentiating.
// Each port has one synthetic unit-flux edge trace.
const porttrack=require('../os_photonics/porttrack.cjs');
function basis(wavelength_nm,t) {
  const z=phase(t);
  return {...input,wavelength_nm,spacing_nm:1e9,port_ids:['left','right'],
    modes:input.channels.map(()=>({n_eff:1,n_eff_error:0,relative_error:1e-6,
      fields:{Ex_V_m:[[z],[z]],Hy_A_m:[[z],[z]],
        Ey_V_m:[[zero,zero]],Hx_A_m:[[zero,zero]]}}))};
}
const aligned=paths(1).samples.map(({wavelength_nm:w,S},i)=>{
  const target=basis(w,0.5*i);
  target.S=S.map(r=>r.map(z=>mul(z,phase(i))));
  return porttrack({reference:basis(1000,0),target,error_source:'synthetic phase registration'});
});
const tracked=portdelay({...input,samples:aligned}).centers[0];
near(tracked.proper_delays_fs[0],1000/299.792458);
check(tracked.alignment_error_fs>0);
for (const override of [{reference_source:'different anchor'},{phase_only_error:null}]) {
  let failed=false;
  try {portdelay({...input,samples:aligned.map((r,i)=>i===3?{...r,...override}:r)});}
  catch {failed=true;}
  check(failed);
}
