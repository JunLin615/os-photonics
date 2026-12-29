'use strict';

const array = (n,f) => Array.from({length:n},(_,i) => f(i));
const positive = x => Number.isFinite(x) && x > 0;
function dot(a,b) {
  let v = 0;
  for (let i=0;i<a.length;i++) v += a[i]*b[i];
  return v;
}

// H = -h² Laplacian + (kh)² (n_peak² - n²), zero exterior samples.
// H is positive definite and has lower bandwidth nx in row-major order.
function operator(diag,nx) {
  const N = diag.length;
  const L = array(N,() => new Float64Array(nx+1));
  for (let i=0;i<N;i++) {
    const first = Math.max(0,i-nx);
    for (let j=first;j<=i;j++) {
      let x = i === j ? diag[i] : (i-j === nx || (i-j === 1 && i%nx)) ? -1 : 0;
      for (let k=first;k<j;k++) x -= L[i][i-k]*L[j][j-k];
      L[i][i-j] = i === j ? Math.sqrt(x) : x/L[j][0];
    }
    if (!positive(L[i][0])) throw new RangeError('unresolved factorization');
  }
  function inverse(v) {
    const x = v.slice();
    for (let i=0;i<N;i++) {
      for (let j=1;j<=Math.min(nx,i);j++) x[i] -= L[i][j]*x[i-j];
      x[i] /= L[i][0];
    }
    for (let i=N-1;i>=0;i--) {
      for (let j=1;j<=Math.min(nx,N-1-i);j++) x[i] -= L[i+j][j]*x[i+j];
      x[i] /= L[i][0];
    }
    return x;
  }
  function apply(v) {
    return v.map((value,i) => diag[i]*value
      - (i%nx ? v[i-1] : 0) - ((i+1)%nx ? v[i+1] : 0)
      - (i >= nx ? v[i-nx] : 0) - (i+nx < N ? v[i+nx] : 0));
  }
  return {inverse,apply};
}

function orthogonalize(q) {
  q.forEach((v,i) => {
    for (let pass=0;pass<2;pass++) {
      for (let j=0;j<i;j++) {
        const a = dot(v,q[j]);
        for (let k=0;k<v.length;k++) v[k] -= a*q[j][k];
      }
    }
    const mag = Math.sqrt(dot(v,v));
    if (!positive(mag)) throw new RangeError('unresolved trial subspace');
    for (let k=0;k<v.length;k++) v[k] /= mag;
  });
}

function rotate(x,y,c,s) {
  for (let i=0;i<x.length;i++) {
    const a = x[i], b = y[i];
    x[i] = c*a-s*b;
    y[i] = s*a+c*b;
  }
}

// Diagonalize the projected operator. Rotate both the trial fields and
// their images so the residual uses the original five-point operator.
function ritz(q,apply) {
  const hq = q.map(apply);
  for (let sweep=0;sweep<24;sweep++) {
    let changed = false;
    for (let i=0;i<q.length;i++) {
      for (let j=i+1;j<q.length;j++) {
        const off = dot(q[i],hq[j]);
        if (Math.abs(off) < 2e-15) continue;
        const tau = (dot(q[j],hq[j])-dot(q[i],hq[i]))/(2*off);
        const t = (tau < 0 ? -1 : 1)/(Math.abs(tau)+Math.hypot(1,tau));
        const c = 1/Math.hypot(1,t);
        rotate(q[i],q[j],c,t*c);
        rotate(hq[i],hq[j],c,t*c);
        changed = true;
      }
    }
    if (!changed) break;
  }
  return q.map((v,i) => {
    const value = dot(v,hq[i]);
    const error = hq[i].map((x,j) => x-value*v[j]);
    return {v,value,residual:Math.sqrt(dot(error,error))};
  }).sort((a,b) => a.value-b.value);
}

module.exports = function channel(input) {
  const {index_grid:grid,spacing_nm,wavelength_nm,n_clad,count=1,
    tolerance_n2=1e-9,max_iterations=80} = input;
  const ny = grid?.length, nx = grid?.[0]?.length;
  if (![spacing_nm,wavelength_nm,n_clad,tolerance_n2].every(positive) ||
      !Number.isInteger(max_iterations) || max_iterations < 1 || max_iterations > 500 ||
      !Number.isInteger(count) || count < 1 || count > 8) {
    throw new RangeError('need positive scales, count 1..8 and max_iterations 1..500');
  }
  if (!Array.isArray(grid) || !(nx >= 3 && nx <= 65 && ny >= 3 && ny <= 65) ||
      !grid.every((row,j) => Array.isArray(row) && row.length === nx &&
        row.every((v,i) => positive(v) && v >= n_clad &&
          ((i && j && i<nx-1 && j<ny-1) || v === n_clad)))) {
    throw new RangeError('need real rectangular 3..65 index samples >= n_clad with a cladding rim');
  }
  const n = grid.flat(), N = n.length, peak = Math.max(...n);
  const contrast = (peak-n_clad)*(peak+n_clad);
  const delta = contrast/(2*peak*peak);
  if (!(delta > 0 && delta <= 0.05)) throw new RangeError('require weak positive guidance, Delta <= 0.05');
  const kh2 = (2*Math.PI*spacing_nm/wavelength_nm)**2;
  if (!positive(kh2) || !positive(kh2*contrast)) throw new RangeError('unresolved grid scale');
  const H = operator(n.map(v => 4+kh2*(peak-v)*(peak+v)),nx);
  // Deterministic mixed-parity starting vectors, including extra modes to
  // reduce the effect of clusters at the requested truncation.
  const q = array(Math.min(N,count+3),j =>
    Float64Array.from(n,(_,i) => Math.cos((i+1)*(j+1)*1.23456)+Math.sin((i+2)*(j+3)*0.753)));
  let pairs, iterations = 0;
  while (iterations < max_iterations) {
    iterations++;
    const next = q.map(H.inverse);
    orthogonalize(next);
    pairs = ritz(next,H.apply);
    if (pairs.slice(0,count).every(p => p.residual/kh2 <= tolerance_n2)) break;
    pairs.forEach((p,i) => { q[i] = p.v; });
  }

  const modes = [], diagnostics = [];
  pairs.slice(0,count).forEach(({v,value,residual},order) => {
    const margin = contrast-value/kh2;
    const residual_n2 = residual/kh2;
    if (![margin,residual_n2].every(Number.isFinite)) throw new RangeError('unresolved eigenpair');
    const status = residual_n2 > tolerance_n2 ? 'unconverged'
      : Math.abs(margin) <= residual_n2 ? 'unresolved_cutoff'
      : margin < 0 ? 'below_cladding' : 'bound_candidate';
    diagnostics.push({order,status,residual_n2,margin_n2:margin});
    if (status !== 'bound_candidate') return;
    let edge_fraction = 0, peakIndex = 0;
    v.forEach((x,i) => {
      if (i<nx || i>=N-nx || i%nx===0 || i%nx===nx-1) edge_fraction += x*x;
      if (Math.abs(x)>Math.abs(v[peakIndex])) peakIndex=i;
    });
    const factor = Math.sign(v[peakIndex])*1e9/spacing_nm;
    const n_eff = Math.sqrt(n_clad*n_clad+margin);
    const field_m_inv = array(ny,j => array(nx,i => v[j*nx+i]*factor));
    modes.push({order,n_eff,beta_rad_m:2e9*Math.PI*n_eff/wavelength_nm,
      residual_n2,edge_fraction,field_m_inv});
  });
  return {
    method:'scalar-dirichlet-inverse-subspace', nx,ny,spacing_nm,wavelength_nm,n_clad,
    delta,iterations,tolerance_n2,diagnostics,modes,
    max_transverse_phase_step_rad:Math.sqrt(kh2*contrast)
  };
};
