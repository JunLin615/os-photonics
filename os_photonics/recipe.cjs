"use strict";

const design = require("./design.cjs");
const check = (ok,msg)=>{ if (!ok) throw new RangeError(msg); };

// Optimize common thickness increments in disjoint sets of layers.
module.exports = function recipe({stack,groups,steps_ticks,quantum_nm,max_evaluations,
    source,targets,scenarios,allowed_materials,holdout_targets}) {
  const integer = n=>Number.isSafeInteger(n) && n>0;
  check(Array.isArray(stack?.layers) && stack.layers.length &&
    Number.isFinite(quantum_nm) && quantum_nm>0 && integer(max_evaluations) &&
    Array.isArray(steps_ticks) && steps_ticks.length &&
    steps_ticks.every((n,i)=>integer(n) && (!i || n<steps_ticks[i-1])) &&
    steps_ticks.at(-1)===1,"expected a positive thickness quantum, budget and decreasing steps ending at one");
  const occupied = new Set();
  check(Array.isArray(groups) && groups.length,"provide adjustable layer groups");
  for (const group of groups) {
    check(Array.isArray(group) && group.length,"empty group");
    for (const i of group) {
      check(Number.isInteger(i) && i>=0 && i<stack.layers.length && !occupied.has(i),
        "invalid or overlapping layer groups");
      occupied.add(i);
    }
  }
  const settings = {source,targets,scenarios,allowed_materials};
  const memo = new Map(), trace = [];
  let rejected = 0;
  function evaluate(ticks) {
    const key = ticks.join(",");
    if (memo.has(key)) return memo.get(key);
    if (memo.size>=max_evaluations) return undefined;
    const layers = stack.layers.map(layer=>({...layer}));
    groups.forEach((group,j)=>{
      check(Number.isSafeInteger(ticks[j]),"unresolved tick count");
      for (const i of group) layers[i].thickness_nm += ticks[j]*quantum_nm;
    });
    let record = null;
    if (layers.every(l=>l.thickness_nm>=0)) {
      const candidate = {id:"trial",stack:{...stack,layers}};
      const result = design({...settings,candidates:[candidate]}).evaluated[0];
      if (result.process_compatible) record={ticks,candidate,result,score:result.binding.score};
    }
    if (!record) rejected++;
    memo.set(key,record);
    return record;
  }
  const initial = evaluate(groups.map(()=>0));
  check(initial,"start with a process-compatible candidate");
  let current = initial;
  function finish(status) {
    const holdout = holdout_targets===undefined ? null :
      design({...settings,targets:holdout_targets,candidates:[current.candidate]}).evaluated[0];
    return {status,evaluations:memo.size,rejected,trace,initial:initial.result,
      ticks:current.ticks,stack:current.candidate.stack,training:current.result,holdout};
  }
  for (const step of steps_ticks) {
    for (;;) {
      let best = current, exhausted = false;
      for (let i=0;i<groups.length;i++) for (const sign of [-1,1]) {
        const trial = current.ticks.slice();
        trial[i] += sign*step;
        const value = evaluate(trial);
        if (value===undefined) exhausted=true;
        else if (value && value.score>best.score) best=value;
      }
      const improved = best!==current;
      current = best;
      trace.push({step,ticks:best.ticks,binding:best.result.binding,
        complete:!exhausted,evaluations:memo.size});
      if (exhausted) return finish("budget_exhausted");
      if (!improved) break;
    }
  }
  return finish("coordinate_stationary");
};
