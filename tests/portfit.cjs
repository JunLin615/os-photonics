'use strict';

const portfit = require('../os_photonics/portfit.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected validation status');
}
const z = [0,0], a = [1,0], b = [0,1];
const base = {wavelength_nm:1000,channels:['L','R'],source:'synthetic',reference_planes_nm:[0,1000],
  trials:[{id:'a',incident:[a,z],outgoing:[z,a],sigma:0.1},
          {id:'b',incident:[z,a],outgoing:[a,z],sigma:0.2}],
  holdout:[{id:'c',incident:[a,b],outgoing:[b,a],sigma:0.3}]};
const full = portfit(base);
near(full.rank,2);
near(full.condition_number,2);
near(full.column_sigma[0],0.1);
near(full.column_sigma[1],0.2);
near(full.validation[0].comparison_sigma,Math.sqrt(0.14));
near(full.heldout_rms,0);
check(full.fit.reciprocal && full.fit.unitary);

// Unequal uncertainty on repeated drive. Weighted mean = (4*1+2)/5.
// Altering validation outputs must not influence the matrix or its error.
const extra = {...base,trials:[...base.trials,{id:'d',incident:[a,z],outgoing:[z,[2,0]],sigma:0.2}]};
const weighted = portfit(extra);
near(weighted.S[1][0][0],1.2);
near(weighted.column_sigma[0],1/Math.sqrt(125));
near(weighted.heldout_rms,0.2/Math.SQRT2);
const changed = portfit({...extra,holdout:[{...base.holdout[0],outgoing:[z,z]}]});
near(changed.heldout_rms,Math.sqrt((1+1.2**2)/2));
check(JSON.stringify(weighted.fit)===JSON.stringify(changed.fit));

// Complex nonorthogonal launch rows. The held-out drive is i*x1 + x2.
const mixed = portfit({...base,
  trials:[{id:'1',incident:[a,b],outgoing:[b,a],sigma:0.1},
          {id:'2',incident:[z,[2,0]],outgoing:[[2,0],z],sigma:0.2}],
  holdout:[{id:'3',incident:[b,a],outgoing:[a,b],sigma:0.3}]});
near(mixed.validation[0].prediction_sigma,Math.sqrt(0.05));
near(mixed.heldout_rms,0);

// Rank one with pivot on the second channel. A scaled complex multiple
// is predictable. An orthogonal launch has no identifiable response.
const partial = portfit({...base,trials:[{id:'p',incident:[a,[0,2]],outgoing:[b,z],sigma:0.1}],
  holdout:[{id:'q',incident:[b,[-2,0]],outgoing:[[-1,0],z],sigma:0.2},
           {...base.holdout[0],incident:[a,z]}]});
check(partial.rank===1 && partial.S===null && partial.condition_number===null);
near(partial.validation[0].prediction_sigma,0.1);
near(partial.heldout_rms,0);
check(partial.scored_count===1 && partial.validation[1].prediction===null);

const weak = {...base,trials:[base.trials[0],{...base.trials[1],incident:[z,[1e-6,0]]}]};
near(portfit(weak).column_sigma[1],200000,1e-6);
check(portfit({...weak,rank_tolerance:1e-5}).heldout_rms===null);
for (const replacement of [{id:'a'},{incident:[a,z]},{sigma:0},{sigma:undefined},
                           {reference_planes_nm:[0,2000]}]) {
  let failed = false;
  try { portfit({...base,holdout:[{...base.holdout[0],...replacement}]}); }
  catch(e) { failed = e instanceof TypeError || e instanceof RangeError; }
  check(failed);
}
