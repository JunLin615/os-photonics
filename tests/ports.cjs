'use strict';

const ports = require('../os_photonics/ports.cjs');
const solve = (sections, incident) => ports({wavelength_nm:1000, basis:'s', sections, incident});
const real = x => [x,0];
const raw = (a,b,c,d) => ({source:'synthetic', S:[[real(a),real(b)],[real(c),real(d)]]});
const segment = (length_nm, alpha_power_m_inv=0) =>
  ({beta_rad_m:4e6*Math.PI, length_nm, alpha_power_m_inv});
function near(x,y) {
  if (!(Math.abs(x-y) < 1e-12)) throw Error(x + ' differs from ' + y);
}
function check(ok) {
  if (!ok) throw Error('unexpected diagnostics');
}

// Power-normalized normal-incidence Fresnel interfaces 1 -> 2 -> 1.
// Quarter-wave input admittance = 4, reflection = (1-4)/(1+4).
const t = 2*Math.sqrt(2)/3;
const front = raw(-1/3,t,t,1/3);
const back = raw(1/3,t,t,-1/3);
const quarter = solve([front,segment(125),back]);
near(quarter.S[0][0][0],-0.6);
near(quarter.S[1][0][1],0.8);
near(quarter.S[1][1][0],-0.6);
near(quarter.missing_W_m,0);
check(quarter.reciprocal && quarter.passive && quarter.unitary);
const half = solve([front,segment(250),back], [[0,0],[1,2]]);
near(half.outgoing[0][0],-1);
near(half.outgoing[0][1],-2);
near(half.outgoing_W_m,5);
near(half.S[1][1][0],0);

// Independent internal-wave construction for asymmetric components.
// Left input 2, right input -1. Internal rightward = 0.4*2 + 0.5*0.2 = 0.9.
// Internal leftward = 0.4*0.9 + 0.16*(-1) = 0.2.
const pair = solve([raw(0.2,0.3,0.4,0.5),raw(0.4,0.16,-0.5,0.1)], [real(2),real(-1)]);
near(pair.outgoing[0][0],0.46);
near(pair.outgoing[1][0],-0.55);
check(!pair.reciprocal);

const loss = solve([segment(100,1e6),segment(200,1e6)]);
near(loss.outgoing_W_m, Math.exp(-0.3));
check(loss.passive && !loss.unitary);
const coherent = solve([raw(0.6,0.6,0.6,0.6)], [real(1),real(-1)]);
near(coherent.outgoing_W_m,0);
near(coherent.max_power_gain,1.44);
check(!coherent.passive && coherent.reciprocal);
const isolator = solve([raw(0,0,1,0)]);
check(!isolator.reciprocal && isolator.passive && !isolator.unitary);

const mirror = raw(1,0,0,1);
for (const sections of [[], [mirror,mirror], [segment(-1)], [segment(1,-1)],
                        [{S:front.S}], [{...front,...segment(2)}]]) {
  let failed = false;
  try { solve(sections); } catch(e) { failed = e instanceof RangeError || e instanceof TypeError; }
  check(failed);
}
