'use strict';

const multiport = require('./multiport.cjs');
const finite = Number.isFinite;
const positive = v => finite(v) && v>0;
const named = v => typeof v==='string' && v.trim().length>0;
const pair = v => Array.isArray(v) && v.length===2 && v.every(finite);
const add = ([a,b],[c,d]) => [a+c,b+d];
const sub = ([a,b],[c,d]) => [a-c,b-d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const scale = ([a,b],s) => [a*s,b*s];
const power = v => v.reduce((s,[a,b]) => s+a*a+b*b,0);
const inner = (a,b) => a.reduce((s,[r,i],k) => add(s,mul([r,-i],b[k])),[0,0]);

// Pivoted modified Gram-Schmidt on weighted incident columns with a
// second orthogonalization pass. Keep the column permutation explicitly.
function factor(X,threshold) {
  const cols = X[0].map((_,j) => X.map(x => x[j]));
  const order = cols.map((_,j) => j);
  const Q = [], R = [];
  const largest = Math.sqrt(Math.max(...cols.map(power)));
  if (!positive(largest)) throw new RangeError('no resolved incident power');
  for (let k=0;k<Math.min(cols.length,X.length);k++) {
    let pivot = k;
    for (let j=k+1;j<cols.length;j++) {
      if (power(cols[j])>power(cols[pivot])) pivot=j;
    }
    const norm = Math.sqrt(power(cols[pivot]));
    if (!(norm>threshold*largest)) break;
    [order[k],order[pivot]] = [order[pivot],order[k]];
    [cols[k],cols[pivot]] = [cols[pivot],cols[k]];
    for (const row of R) [row[k],row[pivot]] = [row[pivot],row[k]];
    const q = cols[k].map(z => scale(z,1/norm));
    Q.push(q);
    const row = cols.map(() => [0,0]);
    row[k] = [norm,0];
    for (let j=k+1;j<cols.length;j++) {
      for (let pass=0;pass<2;pass++) {
        const projection = inner(q,cols[j]);
        row[j] = add(row[j],projection);
        cols[j] = cols[j].map((z,i) => sub(z,mul(q[i],projection)));
      }
    }
    R.push(row);
  }
  return {order,Q,R};
}

module.exports = function portfit(input) {
  const {channels,source,reference_planes_nm,wavelength_nm,trials,holdout,
    tolerance=1e-10,rank_tolerance=1e-12} = input;
  const n = channels?.length;
  const vector = (v,test) => Array.isArray(v) && v.length===n && v.every(test);
  if (!vector(channels,named) || n<1 || n>32 || new Set(channels).size!==n ||
      !named(source) || !positive(wavelength_nm) || !vector(reference_planes_nm,finite) ||
      !Array.isArray(trials) || !trials.length || !Array.isArray(holdout) || !holdout.length ||
      !positive(rank_tolerance) || rank_tolerance>=1 || !finite(tolerance) || tolerance<0) {
    throw new TypeError('require channels, source, wavelength, reference planes, fit and holdout rows');
  }
  const rows = [...trials,...holdout];
  const hasSigma = rows.some(t => t?.sigma!==undefined);
  const ids = new Set(), fitInputs = new Set();
  rows.forEach((t,i) => {
    if (!named(t?.id) || ids.has(t.id) || !vector(t.incident,pair) || !vector(t.outgoing,pair) ||
        !positive(power(t.incident)) || !finite(power(t.outgoing)) || (hasSigma && !positive(t.sigma))) {
      throw new RangeError('need distinct trial ids, complex vectors, nonzero drive and consistent positive sigma');
    }
    ids.add(t.id);
    const key = JSON.stringify(t.incident);
    if (i<trials.length) fitInputs.add(key);
    else if (fitInputs.has(key)) throw new RangeError('holdout used the same excitation as a fit row');
    for (const key of ['channels','reference_planes_nm','wavelength_nm']) {
      if (key in t && JSON.stringify(t[key])!==JSON.stringify(input[key])) {
        throw new RangeError('mixed trial reference convention');
      }
    }
  });
  const unit = hasSigma ? trials.reduce((s,t) => Math.min(s,t.sigma),Infinity) : 1;
  const weighted = trials.map(t => {
    const weight = hasSigma ? unit/t.sigma : 1;
    if (!positive(weight)) throw new RangeError('unresolved uncertainty scale');
    return {incident:t.incident.map(z => scale(z,weight)),outgoing:t.outgoing.map(z => scale(z,weight))};
  });
  const {Q,R,order} = factor(weighted.map(t => t.incident),rank_tolerance);
  const rank = Q.length;
  const fit = rank===n ? multiport({trials:weighted,wavelength_nm,channels,source,tolerance}) : null;
  const responses = Q.map(q => channels.map((_,j) => inner(q,weighted.map(t => t.outgoing[j]))));

  // A new row x is estimable only if c^T R = x[order] for some c.
  // Its prediction then equals c^T Q^H Y. Circular complex RMS noise
  // on every weighted response is unit, so the propagated RMS is unit ||c||.
  function coordinates(x) {
    const c = [];
    let squared = 0;
    order.forEach((j,k) => {
      let z = x[j];
      for (let i=0;i<c.length;i++) z = sub(z,mul(c[i],R[i][k]));
      if (k<rank) c.push(scale(z,1/R[k][k][0]));
      else squared += power([z]);
    });
    return {c,relative_defect:Math.sqrt(squared/power(x))};
  }
  const validation = holdout.map(t => {
    const {c,relative_defect} = coordinates(t.incident);
    const detail = {id:t.id,relative_defect};
    if (relative_defect>rank_tolerance) return {...detail,status:'outside_excited_span',prediction:null};
    const prediction = channels.map((_,j) => fit
      ? fit.S[j].reduce((s,z,k) => add(s,mul(z,t.incident[k])),[0,0])
      : c.reduce((s,z,k) => add(s,mul(z,responses[k][j])),[0,0]));
    const residual = prediction.map((z,j) => sub(z,t.outgoing[j]));
    const rms = Math.sqrt(power(residual)/n);
    const prediction_sigma = hasSigma ? unit*Math.sqrt(power(c)) : null;
    const comparison_sigma = hasSigma ? Math.hypot(prediction_sigma,t.sigma) : null;
    if (!finite(rms) || (hasSigma && !positive(comparison_sigma))) throw new RangeError('unresolved prediction scale');
    return {...detail,status:'predicted',prediction,residual,rms,prediction_sigma,comparison_sigma,
      rms_over_sigma:hasSigma ? rms/comparison_sigma : null};
  });
  const scored = validation.filter(t => t.status==='predicted');
  const column_sigma = fit && hasSigma ? channels.map((_,j) => {
    const axis = channels.map((_,i) => [Number(i===j),0]);
    return unit*Math.sqrt(power(coordinates(axis).c));
  }) : null;
  return {
    method:'weighted-port-validation',channels,source,reference_planes_nm,wavelength_nm,
    rank,rank_tolerance,condition_number:fit?.condition_number ?? null,
    pivot_channels:order.slice(0,rank).map(i => channels[i]),
    weighted:hasSigma,column_sigma,fit,S:fit?.S ?? null,
    validation,scored_count:scored.length,
    heldout_rms:scored.length ? Math.sqrt(scored.reduce((s,t) => s+t.rms**2,0)/scored.length) : null
  };
};
