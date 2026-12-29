'use strict';

const multiport = require('../os_photonics/multiport.cjs');
function near(x,y,tol=1e-11) {
  if (!(Math.abs(x-y)<tol)) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected diagnostic');
}
const zero = [0,0], one = [1,0], i = [0,1];
const base = {source:'synthetic',wavelength_nm:1000,channels:['L0','L1','R0']};
const solve = trials => multiport({...base,trials});

// A nonreciprocal, lossless 3-cycle with phases. Mix complex inputs.
const rows = [[one,i,zero], [zero,one,one], [i,zero,one], [one,one,i]];
const cycle = solve(rows.map(incident => {
  const [[a,b],[c,d],[e,f]] = incident;
  return {incident,outgoing:[[-f,e],[a,b],[d,-c]]};
}));
near(cycle.S[0][2][1],1);
near(cycle.S[1][0][0],1);
near(cycle.S[2][1][1],-1);
near(cycle.residual_W_m,0);
check(cycle.unitary && cycle.passive && !cycle.reciprocal);

// Each individual launch has outgoing power 0.48. A coherent
// combination has power 1.44. Verify the maximizing vector directly.
const axes = [[one,zero,zero],[zero,one,zero],[zero,zero,one]];
const gain = solve(axes.map(incident => ({incident,outgoing:Array(3).fill([0.4,0])})));
near(gain.max_power_gain,1.44);
near(gain.min_power_gain,0);
check(!gain.unitary && !gain.passive && gain.reciprocal);
const sum = gain.worst_incident.reduce(([a,b],[c,d]) => [a+c,b+d],zero);
near(3*(0.4*Math.hypot(...sum))**2,1.44);

// Paired synthetic observations perturb one output by +/-0.1.
const noisy = solve([
  {incident:axes[0],outgoing:[[1.1,0],zero,zero]},
  {incident:axes[0],outgoing:[[0.9,0],zero,zero]},
  {incident:axes[1],outgoing:axes[1]},
  {incident:axes[2],outgoing:axes[2]}
]);
near(noisy.condition_number,Math.SQRT2);
near(noisy.S[0][0][0],1);
near(noisy.residual_W_m,0.02);
near(noisy.relative_residual,Math.sqrt(0.02/4.02));

// Ill-conditioned but identifiable, followed by exact rank deficiency.
const weak = solve([axes[0],axes[1],[zero,zero,[0,1e-7]]]
  .map(incident => ({incident,outgoing:[zero,zero,zero]})));
near(weak.condition_number/1e7,1);
check(weak.relative_residual === null && weak.passive);
for (const inputs of [[axes[0],axes[1]], [axes[0],axes[1],axes[1]],
  [axes[0],axes[1],[one,i,zero]], [axes[0],axes[1],[0,1,2]]]) {
  let failed = false;
  try { solve(inputs.map(incident => ({incident,outgoing:incident}))); }
  catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
