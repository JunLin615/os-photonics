"use strict";

const calibrate = require("./calibrate.cjs");
function check(ok,reason) {
  if (!ok) throw new RangeError(reason);
}

// Search a bounded continuous thickness for each discrete material hypothesis.
// Cache fit evaluations. Re-evaluate all local candidates with holdout rows only
// after collecting the minima so validation data cannot affect search order.
module.exports = function profile(input) {
  const {stack,layer,materials,bounds_nm,intervals,tolerance_nm,
    observations,correlations={},delta_chi2,probes=[]} = input;
  check(Array.isArray(stack.layers) && Number.isInteger(layer) && stack.layers[layer],
    "select one layer by zero-based index");
  check(Array.isArray(materials) && materials.length && materials.every(m=>
    typeof m.id==="string" && m.id.trim() && m.n!==undefined) &&
    new Set(materials.map(m=>m.id)).size===materials.length, "use unique material hypotheses");
  check(Array.isArray(bounds_nm) && bounds_nm.length===2 && bounds_nm.every(Number.isFinite)
    && bounds_nm[0]>=0 && bounds_nm[0]<bounds_nm[1] &&
    Number.isSafeInteger(intervals) && intervals>=4 && intervals%2===0 &&
    Number.isFinite(tolerance_nm) && tolerance_nm>0, "invalid thickness search");
  const [lo,hi] = bounds_nm;
  const fit = observations.filter(row=>row.split==="fit");
  const candidates = [], minima = [], diagnostics = [];
  for (const {id,n} of materials) {
    const cache = new Map();
    function stackAt(d) {
      return {...stack,layers:stack.layers.map((item,i)=>i===layer ?
        {...item,n,material:id,thickness_nm:d} : item)};
    }
    function loss(d) {
      if (!cache.has(d)) {
        const score = calibrate({candidates:[stackAt(d)], observations:fit,
          correlations:{fit:correlations.fit},delta_chi2:0}).scores[0].fit_chi2;
        check(Number.isFinite(score),"unresolved residual");
        cache.set(d,score);
      }
      return cache.get(d);
    }
    function scan(count) {
      const x = Array.from({length:count+1},(_,j)=>j===count ? hi : lo+(hi-lo)*j/count);
      check(new Set(x).size===x.length,"unresolved search grid");
      const y = x.map(loss);
      const results = [], flat = y.every(v=>v===y[0]);
      for (let j=0;j<=count;j++) {
        if ((j && y[j]>y[j-1]) || (j<count && y[j]>y[j+1])) continue;
        if (j && flat) break;
        let a = x[Math.max(j-1,0)], b = x[Math.min(j+1,count)];
        let best = x[j];
        for (let k=0;k<128 && b-a>tolerance_nm;k++) {
          const left = a+(b-a)*0.3819660112501051;
          const right = b-(b-a)*0.3819660112501051;
          for (const d of [left,right]) if (loss(d)<loss(best)) best=d;
          if (loss(left)<loss(right)) b=right;
          else a=left;
        }
        check(b-a<=tolerance_nm,"unresolved search tolerance");
        if (results.length && Math.abs(best-results.at(-1).thickness_nm)<=tolerance_nm) continue;
        results.push({material:id,thickness_nm:best,fit_chi2:loss(best),
          boundary:best===lo || best===hi});
      }
      return {results,flat};
    }
    const coarse = scan(intervals/2), fine = scan(intervals);
    const delta = coarse.results.length!==fine.results.length ? null :
      Math.max(...fine.results.map((m,i)=>Math.abs(m.thickness_nm-coarse.results[i].thickness_nm)));
    diagnostics.push({material:id,coarse_count:coarse.results.length,fine_count:fine.results.length,
      flat_grid:fine.flat,max_minimum_shift_nm:delta,evaluations:cache.size});
    if (fine.flat) {
      // In a flat profile neither thickness endpoint can be excluded.
      fine.results.push({material:id,thickness_nm:hi,fit_chi2:loss(hi),boundary:true});
    }
    for (const m of fine.results) {
      minima.push(m);
      candidates.push(stackAt(m.thickness_nm));
    }
  }
  const comparison = calibrate({candidates,observations,correlations,delta_chi2,probes});
  return {minima,diagnostics,...comparison};
};
