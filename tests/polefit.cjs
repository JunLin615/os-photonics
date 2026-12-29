'use strict';
const polefit=require('../os_photonics/polefit.cjs');
function check(v) { if (!v) throw Error('polefit validation failed'); }
function near(a,b,e=1e-9) { if (!(Math.abs(a-b)<e)) throw Error(a+' vs '+b); }
const row=x=>{
  const t=[x*x/(1+x*x),-x/(1+x*x)],z=[0,0];
  return {wavelength_nm:1000/(1+0.0005*x),S:[[z,t],[t,z]]};
};
const input={source:'synthetic notch',kind:'synthetic',channels:['L','R'],
  reference_planes_nm:[0,0],samples:[4,1,0,-1,-4].map(row),
  holdout:[0.5,-0.5].map(row),wavelengths_nm:[1000]};
const r=polefit(input);

check(r.status==='accepted' && r.passivity.status==='bounded');
near(r.model.Q,1000);
near(r.model.resonance_nm,1000);
near(r.predictions[0].max_power_gain,0);
const zero=[0,0];

// Independent all-pass polar phase, Q=1e5. A known delay introduces
// many additional turns across the sampled band. Mix both eigenchannels.
const delay=50000;
function allpass(x) {
  const wavelength_nm=1550/(1+x/200000);
  const angle=2*Math.atan(x);
  const t=2*Math.PI*299.792458*delay/wavelength_nm;
  const wave=a=>[Math.cos(a),Math.sin(a)];
  const [a,b]=wave(angle+t),[c,d]=wave(t);
  const diag=[(a+c)/2,(b+d)/2], cross=[(a-c)/2,(b-d)/2];
  return {wavelength_nm,S:[[diag,cross],[cross,diag]]};
}
const wrapped={...input,reference_delays_fs:[delay/2,delay/2],
  samples:[1000,3,1,0,-1,-3,-1000].map(allpass),
  holdout:[0.4,-0.9,20].map(allpass),wavelengths_nm:[allpass(-0.2).wavelength_nm]};
const fit=polefit(wrapped);
check(fit.status==='accepted');
near(fit.model.Q,1e5,0.01);
near(fit.predictions[0].max_power_gain,1,1e-7);
const t=allpass(-0.2).S[0][1];
near(fit.predictions[0].S[0][1][0],t[0],1e-7);
near(fit.predictions[0].S[0][1][1],t[1],1e-7);
check(polefit({...wrapped,reference_delays_fs:[0,0]}).status==='rejected');

// Hidden gain between passive samples: |S21| peaks at 1.05.
function gainPeak(x) {
  const t=[1.05/(1+x*x),1.05*x/(1+x*x)];
  return {...row(x),S:[[zero,t],[t,zero]]};
}
const active=polefit({...input,samples:[4,2,1,-1,-2,-4].map(gainPeak),
  holdout:[0.5,-0.5].map(gainPeak)});
check(active.reason==='passivity_active' && active.model===null && active.predictions.length===0);
check(active.passivity.gain_lower>1.1);
const flat=input.samples.map(s=>({...s,S:[[zero,zero],[zero,zero]]}));
check(polefit({...input,samples:flat}).reason==='unidentified_pole');
const reverse=v=>({...v,S:v.S.map(row=>row.map(([a,b])=>[a,-b]))});
check(polefit({...input,samples:input.samples.map(reverse)}).reason==='unstable_or_unresolved_pole');
const wrong=polefit({...input,holdout:[{...row(0.5),S:row(0).S},row(-0.5)]});
check(wrong.reason==='holdout_mismatch' && wrong.model===null);
near(wrong.fit_errors[0].error_F,r.fit_errors[0].error_F,1e-15);
check(polefit({...input,holdout:[2,-2].map(row)}).reason==='insufficient_line_coverage');
for (const bad of [{holdout:[row(0),row(0.2)]},{wavelengths_nm:[1100]},
  {holdout:[{...row(0.3),channels:['R','L']},row(0.7)]}]) {
  let failed=false;
  try {polefit({...input,...bad});} catch {failed=true;}
  check(failed);
}

// Reconstruct from the serialized physical-frequency parameters alone.
const saved=JSON.parse(JSON.stringify(r.model));
const [wr,wi]=saved.pole_rad_fs;
const [a,b]=saved.residue_rad_fs[1][0];
const [u,v]=saved.background[1][0];
const novel=row(0.33), delta=2*Math.PI*299.792458/novel.wavelength_nm-wr;
const norm=delta*delta+wi*wi;
near(u+(a*delta-b*wi)/norm,novel.S[1][0][0]);
near(v+(a*wi+b*delta)/norm,novel.S[1][0][1]);
