"use strict";

const four = fn => Array.from({length:4}, (_,i) => fn(i));
const dot = (x,y) => x.reduce((s,a,i) => s + a*y[i],0);
const named = x => typeof x === "string" && x.trim();
const positive = x => Number.isFinite(x) && x>0;
function checked(x) {
  if (!Number.isFinite(x)) throw Error("unresolved polarimetry scaling");
  return x;
}

// One-sided Jacobi SVD of the whitened design. Rotate columns and the
// matching right singular vectors together. Avoid solving normal equations.
function orthogonalize(columns) {
  const vectors = four(i => four(j => Number(i===j)));
  for (let sweep=0; sweep<50; sweep++) {
    let done = true;
    for (let p=0; p<3; p++) for (let q=p+1; q<4; q++) {
      const a = dot(columns[p],columns[p]), b = dot(columns[q],columns[q]);
      const cross = dot(columns[p],columns[q]);
      if (Math.abs(cross) <= 1e-14*Math.sqrt(a)*Math.sqrt(b) || !a || !b) continue;
      const z = (b-a)/(2*cross);
      const t = (z<0 ? -1 : 1)/(Math.abs(z)+Math.hypot(1,z));
      const c = 1/Math.hypot(1,t), s = t*c;
      for (const matrix of [columns,vectors]) {
        const x = matrix[p], y = matrix[q];
        for (let i=0; i<x.length; i++) {
          const u = x[i], v = y[i];
          x[i] = c*u-s*v;
          y[i] = s*u+c*v;
        }
      }
      done = false;
    }
    if (done) return columns.map((col,i) => ({
      col, v:vectors[i], value:Math.sqrt(dot(col,col))
    })).sort((a,b) => b.value-a.value);
  }
  throw Error("polarimetry SVD did not converge");
}

module.exports = function polarimetry({observations,source,kind,instrument,specimen,
                                        rank_rtol=1e-12}) {
  if (![source,instrument,specimen].every(named) || !["synthetic","measured"].includes(kind))
    throw Error("provide source, instrument, specimen and kind");
  if (!Array.isArray(observations) || !positive(rank_rtol) || rank_rtol>=1)
    throw Error("provide observations and 0 < rank_rtol < 1");
  const ids = new Set(), fit = [];
  for (const row of observations) {
    const {id,split,response,power_W,sigma_W} = row;
    if (!named(id) || ids.has(id.trim()) || !["fit","holdout"].includes(split) ||
        !Number.isFinite(power_W) || !positive(sigma_W)) throw Error("invalid observation");
    ids.add(id.trim());
    if (!Array.isArray(response) || response.length!==4 || !response.every(Number.isFinite))
      throw Error("expected analyzer row for I,Q,U,V");
    const contrast = Math.hypot(...response.slice(1));
    if (!positive(response[0]) || contrast > response[0]*(1+1e-14) ||
        response[0]+contrast > 1+1e-14) throw Error("expected passive power analyzer");
    if (split==="fit") fit.push(row);
  }
  if (!fit.length) throw Error("missing fit rows");

  // Divide the whitened system by its largest coefficient before rotations.
  const scale = fit.reduce((m,r) => Math.max(m,r.response[0]/r.sigma_W),0);
  if (!positive(scale)) throw Error("invalid whitening scale");
  const decomposition = orthogonalize(four(i =>
    fit.map(r => r.response[i]/r.sigma_W/scale)));
  const singular_values_per_W = decomposition.map(d => checked(d.value*scale));
  const rank = decomposition.filter(d => d.value>rank_rtol*decomposition[0].value).length;
  const diagnostics = {rank,rank_rtol,singular_values_per_W,fit_count:fit.length,
    holdout_count:observations.length-fit.length};
  if (rank<4) return {...diagnostics,status:"rank_deficient",stokes_W:null,
    covariance_W2:null,condition_2:null,fit_chi2:null,holdout_chi2:null,residuals:null};

  const b = fit.map(r => checked(r.power_W/r.sigma_W/scale));
  const coeff = decomposition.map(d => dot(d.col,b)/(d.value*d.value));
  const stokes_W = four(i => checked(dot(coeff,decomposition.map(d => d.v[i]))));
  const covariance_W2 = four(i => four(j => checked(decomposition.reduce((s,d,k) =>
    s+d.v[i]*d.v[j]*(1/singular_values_per_W[k])**2,0))));
  if (!covariance_W2.every((row,i) => positive(row[i]))) throw Error("unresolved covariance");
  const [I,Q,U,V] = stokes_W;
  const polarized = Math.hypot(Q,U,V);
  const physical_margin_W = checked(I-polarized);
  const roundoff_W = 64*Number.EPSILON*Math.max(Math.abs(I),polarized);
  const status = physical_margin_W < -roundoff_W ? "nonphysical" :
    (physical_margin_W<=roundoff_W ? "boundary" : "physical");
  const residuals = observations.map(({response,id,split,power_W,sigma_W}) => {
    const predicted_W = checked(dot(response,stokes_W));
    const residual_W = checked(predicted_W-power_W);
    return {id,split,predicted_W,residual_W,z:checked(residual_W/sigma_W)};
  });
  const score = split => checked(residuals.reduce((s,r) => s+(r.split===split ? r.z*r.z : 0),0));
  return {...diagnostics,status,stokes_W,covariance_W2,physical_margin_W,roundoff_W,
    degree_of_polarization:I>0 ? checked(polarized/I) : null,
    condition_2:checked(decomposition[0].value/decomposition[3].value),
    fit_chi2:score("fit"),fit_dof:fit.length-4,
    holdout_chi2:diagnostics.holdout_count ? score("holdout") : null,residuals};
};
