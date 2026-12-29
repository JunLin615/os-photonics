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
