"use strict";

const film = require("./film.cjs");
function check(valid, reason) {
  if (!valid) throw new RangeError(reason);
}

// Enumerate a user-supplied finite design set. No priors or confidence
// levels are attached to the caller's chi-square tolerance.
module.exports = function calibrate({candidates, observations, probes=[],
                                    delta_chi2, process=[]}) {
  check(Number.isFinite(delta_chi2) && delta_chi2>=0, "invalid delta_chi2");
  check(Array.isArray(observations) && observations.length &&
    Array.isArray(candidates) && candidates.length, "empty observations or designs");
  const ids = new Set();
  for (const row of observations) {
    check(["fit","holdout"].includes(row.split) && ["measured","synthetic"].includes(row.kind)
      && ["R","T"].includes(row.quantity) && Number.isFinite(row.value)
      && Number.isFinite(row.sigma) && row.sigma>0, "invalid observation");
    for (const key of ["id","source","specimen","instrument"]) {
      check(typeof row[key]==="string" && row[key].trim(), "missing "+key);
    }
    check(!ids.has(row.id), "reused observation id");
    ids.add(row.id);
  }
  check(observations.some(row=>row.split==="fit"), "missing fit data");

  function predict(stack, row) {
    const {quantity, samples} = row;
    check(["R","T"].includes(quantity) && Array.isArray(samples) && samples.length,
      "expected R or T and instrument samples");
    let weight = 0, value = 0;
    for (const {weight:w,wavelength_nm,angle_deg,polarization} of samples) {
      check(Number.isFinite(w) && w>0 && Number.isFinite(angle_deg), "invalid kernel");
      const response = film({...stack,wavelength_nm,angle_deg,polarization});
      value += w*response[quantity];
      weight += w;
    }
    check(Number.isFinite(value/weight), "invalid weighted power");
    return value/weight;
  }

  const rejected = [], scores = [];
  candidates.forEach((stack,index)=>{
    check(Array.isArray(stack.layers), "expected layers");
    if (process.length) {
      check(process.length===stack.layers.length, "one constraint per layer");
      const violations = [];
      process.forEach(({min_nm,max_nm,allowed},i)=>{
        check(Number.isFinite(min_nm) && Number.isFinite(max_nm)
          && min_nm>=0 && max_nm>=min_nm && Array.isArray(allowed) && allowed.length
          && allowed.every(v=>typeof v==="string" && v.trim()), "invalid constraint");
        const {material,thickness_nm:d} = stack.layers[i];
        if (!allowed.includes(material) || !(d>=min_nm && d<=max_nm)) violations.push(i);
      });
      if (violations.length) {
        rejected.push({index,violations});
        return;
      }
    }
    const residuals = observations.map(row=>{
      const predicted = predict(stack,row);
      return {id:row.id,split:row.split,predicted,z:(predicted-row.value)/row.sigma};
    });
    function score(split) {
      const values = residuals.filter(r=>r.split===split);
      return values.length ? values.reduce((s,r)=>s+r.z*r.z,0) : null;
    }
    scores.push({index,residuals,fit_chi2:score("fit"),holdout_chi2:score("holdout")});
  });
  check(scores.length, "no process-compatible candidate");
  scores.sort((a,b)=>a.fit_chi2-b.fit_chi2);
  const retained = scores.filter(s=>s.fit_chi2<=scores[0].fit_chi2+delta_chi2).map(s=>s.index);
  function range(values) {
    const min = Math.min(...values), max = Math.max(...values);
    return {min,max,span:max-min};
  }
  const predictions = probes.map(row=>range(retained.map(i=>predict(candidates[i],row))));
  const first = candidates[retained[0]].layers;
  const thickness_nm = retained.every(i=>candidates[i].layers.length===first.length)
    ? first.map((_,j)=>range(retained.map(i=>candidates[i].layers[j].thickness_nm))) : null;
  return {scores,rejected,retained,thickness_nm,predictions};
};
