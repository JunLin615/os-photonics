'use strict';

const ring = require('../os_photonics/ring.cjs');
const base = {wavelengths_nm:[1000],length_nm:100000,n_eff:1.5,coupling_power:0.2};
const solve = options => ring({...base,...options}).samples[0];
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected ring diagnostic');
}

const matched = solve({drop_coupling_power:0.2});
near(matched.through_power,0);
near(matched.drop_power,1);
near(matched.buildup,5);
near(matched.stored_energy_J/matched.round_trip_s,4.5);
check(matched.regime==='critical' && matched.through_phase_rad===null);
near(solve({length_nm:101000,drop_coupling_power:0.2,n_eff:1}).drop[0],1);
const alpha = -Math.log(0.8)/1e-4;
const absorbed = solve({alpha_power_m_inv:alpha,input_W:2});
near(absorbed.lost_W,2);
near(absorbed.through_power,0);
near(absorbed.stored_energy_J/absorbed.round_trip_s,2/(alpha*1e-4));
const complex = solve({n_eff:[1.5,alpha*1e-6/(4*Math.PI)]});
near(complex.loss_power,1);
near(solve({coupling_power:0}).through[0],1);
near(solve({coupling_power:1}).through[0],-1);
near(solve({coupling_power:1,drop_coupling_power:1}).drop_power,1);
near(solve({coupling_power:1,alpha_power_m_inv:800000}).through[0]/Math.exp(-40),-1);
near(solve({wavelengths_nm:[1001]}).through_power,1);
check(solve({coupling_power:1e-16}).status==='unresolved_phase');

// Sum the independent paths directly. At each interaction use t and
// +i sqrt(K). Carry complex phase without integer-turn reduction.
const add = ([a,b],[c,d]) => [a+c,b+d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const K=0.24, J=0.13, loss=1200, L=1e-4, lambda=1003;
const p = Math.PI*1.5*1e5/lambda;
const half = [Math.cos(p),Math.sin(p)].map(x => x*Math.exp(-loss*L/4));
let through = [Math.sqrt(1-K),0], drop = [0,0], wave = [0,Math.sqrt(K)];
for (let m=0;m<300;m++) {
  const mid = mul(wave,half);
  drop = add(drop,mul(mid,[0,Math.sqrt(J)]));
  const end = mul(mul(mid,[Math.sqrt(1-J),0]),half);
  through = add(through,mul(end,[0,Math.sqrt(K)]));
  wave = mul(end,[Math.sqrt(1-K),0]);
}
const off = solve({wavelengths_nm:[lambda],coupling_power:K,drop_coupling_power:J,alpha_power_m_inv:loss});
for (const k of [0,1]) {
  near(off.through[k],through[k]);
  near(off.drop[k],drop[k]);
}
near(off.balance_error,0);
const table = {source:'synthetic',samples:[[900,1.51,0],[1100,1.49,0]]};
near(solve({n_eff:table}).group_index,1.6);
check(solve({n_eff:table,wavelengths_nm:[900]}).stored_energy_J===null);
for (const options of [{coupling_power:-1},{drop_coupling_power:1.1},{alpha_power_m_inv:-1},
                        {length_nm:0},{n_eff:table,wavelengths_nm:[800]}]) {
  let failed = false;
  try { solve(options); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
