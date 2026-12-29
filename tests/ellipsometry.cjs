'use strict';
const solve=require('../os_photonics/ellipsometry.cjs');
function near(a,b,tol=1e-10) {
  if (Array.isArray(b)) {
    if (a.length!==b.length) throw Error('shape mismatch');
    b.forEach((v,i)=>near(a[i],v,tol));
  } else if (!Number.isFinite(a)||Math.abs(a-b)>tol) throw Error('expected '+b+', got '+a);
}
function check(ok) { if (!ok) throw Error('ellipsometry assertion failed'); }
const air={substrate_n:1.5};
const sample={wavelength_nm:600,angle_deg:0};
const base={reference:'ray',stack:air,samples:[sample]};
const normal=solve(base).samples[0];
near(normal.rho,[-1,0]);
near(normal.psi_deg,45);
near(normal.delta_deg,-180);
const fixed=solve({...base,reference:'tangential'}).samples[0];
near(fixed.rho,[1,0]);
near(fixed.delta_deg,0);

// At 60 degrees in sqrt(2) onto air, rs=-i and ray rp=-0.6-0.8i.
const tir={...base,stack:{incident_n:Math.SQRT2,substrate_n:1},
  samples:[{...sample,angle_deg:60}]};
const total=solve(tir).samples[0];
near(total.rs,[0,-1]);
near(total.rp,[-0.6,-0.8]);
near(total.rho,[0.8,-0.6]);
near(total.psi_deg,45);
near(total.delta_deg,-Math.atan(0.75)*180/Math.PI);
near(solve({...tir,branch_start_deg:0}).samples[0].delta_deg,total.delta_deg+360);

// Reflection nulls: p at Brewster, s at a quarter-wave admittance match.
const brewster={...sample,angle_deg:Math.atan(1.5)*180/Math.PI};
const weak=solve({...base,samples:[brewster]}).samples[0];
check(weak.status==='p_weak'&&weak.delta_deg===null);
near(weak.rho,[0,0]);
near(weak.psi_deg,0);
const q=Math.sqrt(Math.sqrt(0.5)*Math.sqrt(1.75));
const anti=solve({...base,samples:[{...sample,angle_deg:45}],
  stack:{substrate_n:1.5,layers:[{n:Math.sqrt(q*q+0.5),thickness_nm:150/q}]}}).samples[0];
check(anti.status==='s_weak'&&anti.delta_deg===null&&anti.rho===null);
near(anti.psi_deg,90);
const dark=solve({...base,stack:{substrate_n:1}}).samples[0];
check(dark.status==='both_weak'&&dark.psi_deg===null&&dark.delta_deg===null);

// Circular residuals and robust score. Reference conversion contributes
// 180 degrees without changing the observed Psi.
const obs={id:'1',kind:'synthetic',source:'analytic',specimen:'A',instrument:'ideal',
  reference:'ray',split:'fit',delta_deg:179,sigma_delta_deg:0.25};
const measured={...sample,observation:obs};
const robust=solve({...base,samples:[measured],huber_z:2});
near(robust.residuals[0].residual_deg,1);
near(robust.fit_score,12);
near(solve({...base,samples:[{...sample,observation:{...obs,
  reference:'tangential',delta_deg:-1}}]}).fit_score,16);

// A weak fit phase is never silently discarded. Holdouts cannot rerank.
const candidates=[air,{substrate_n:2},{substrate_n:1}];
const hold={...brewster,observation:{...obs,id:'2',split:'holdout',delta_deg:0}};
const ranked=solve({reference:'ray',samples:[measured,hold],candidates,delta_score:0});
near(ranked.retained,[0,1]);
check(ranked.scores[0].holdout_score===null&&ranked.scores[2].fit_score===null);
const none=solve({reference:'ray',samples:[{...brewster,observation:obs}],
  candidates:[air],delta_score:0});
check(none.best_index===null&&!none.retained.length);

const scan=solve({...base,unwrap:true,samples:[sample,brewster,{...sample,angle_deg:65}]});
check(scan.samples[1].delta_unwrapped_deg===null);
near(scan.samples[2].delta_unwrapped_deg,0);
for (const invalid of [{reference:undefined},{amplitude_floor:-1},{branch_start_deg:1},
    {samples:[measured,measured]},{samples:[{...sample,observation:{...obs,reference:null}}]}]) {
  let threw=false;
  try { solve({...base,...invalid}); } catch { threw=true; }
  check(threw);
}

// A smooth spectrum crossing the cut should not acquire a spurious turn.
const crossing=solve({...base,unwrap:true,
  stack:{substrate_n:1.5,layers:[{n:2.1,thickness_nm:100}]},
  samples:[760,800].map(wavelength_nm=>({wavelength_nm,angle_deg:45}))}).samples;
check(crossing[1].delta_deg>179&&crossing[0].delta_deg<-178);
near(crossing[1].delta_unwrapped_deg,crossing[1].delta_deg-360);
const psiOnly={...obs,delta_deg:null,psi_deg:44,sigma_psi_deg:0.5};
near(solve({...base,samples:[{...sample,observation:psiOnly}]}).fit_score,4);
