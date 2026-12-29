'use strict'
const search=require('../os_photonics/recipe.cjs')
const input=require('../os_photonics/examples.cjs').recipe
const target=input.targets[0]
const second={...target,samples:[{...target.samples[0],wavelength_nm:300}]}
const result=search({...input,holdout_targets:[second]})
function check(v) {if (!v) throw Error('unexpected recipe result')}
check(result.status==='coordinate_stationary' && result.rejected>0)
check(result.stack.layers[0].thickness_nm===75)
check(Math.abs(result.training.cases[0].metrics[0].mean-0.36)<1e-12)
check(result.training.meets_limits && !result.holdout.meets_limits)
check(result.holdout.cases[0].metrics[0].mean<1e-20)
check(JSON.stringify(search(input).trace)===JSON.stringify(result.trace))
const short=search({...input,max_evaluations:2})
check(short.status==='budget_exhausted' && !short.trace[0].complete)
const limited=search({...input,scenarios:[{id:'plus',delta_nm:[20]}]})
check(limited.stack.layers[0].thickness_nm<=70)
// Two identical adjacent layers with the same index reduce to one.
// A single tick adjusts both by half a nanometer.
const layer={n:2,thickness_nm:25,bounds_nm:[10,50]}
const tied=search({...input,stack:{substrate_n:1,layers:[layer,layer]},groups:[[0,1]],quantum_nm:0.5})
check(tied.stack.layers.every(l=>l.thickness_nm===37.5))
for (const bad of [{groups:[[0],[0]]},{steps_ticks:[2]},{max_evaluations:0}]) {
  let rejected=false
  try { search({...input,...bad}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected)
}
