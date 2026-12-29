'use strict';

const modes = require('./modes.cjs');
const positive = x => Number.isFinite(x) && x>0;
const array = (n,f) => Array.from({length:n},(_,j) => f(j));
const dot = (x,y) => x.reduce((s,v,i) => s+v*y[i],0);
const sinc = x => x===0 ? 1 : Math.sin(x)/x;
const norm = ([r,i]) => r*r+i*i;
const sub = ([r,i],[a,b]) => [r-a,i-b];
const mul = ([r,i],[a,b]) => [r*a-i*b,r*b+i*a];
const div = (x,[a,b]) => mul(x,[a,-b]).map(v => v/(a*a+b*b));

// Real symmetric Jacobi eigenproblem, with eigenvectors stored by column.
function eigen(A) {
  const n = A.length;
  const V = array(n,i => array(n,j => Number(i===j)));
  for (let sweep=0;sweep<60;sweep++) {
    let changed = false;
    for (let i=0;i<n;i++) for (let j=i+1;j<n;j++) {
      const off = A[i][j];
      if (Math.abs(off)<1e-14) continue;
      const tau = (A[j][j]-A[i][i])/(2*off);
      const t = (tau<0 ? -1 : 1)/(Math.abs(tau)+Math.hypot(1,tau));
      const c = 1/Math.hypot(1,t), s = c*t;
      A[i][i] -= t*off;
      A[j][j] += t*off;
      A[i][j] = A[j][i] = 0;
      for (let k=0;k<n;k++) {
        if (k!==i && k!==j) {
          const a = A[k][i], b = A[k][j];
          A[i][k] = A[k][i] = c*a-s*b;
          A[j][k] = A[k][j] = s*a+c*b;
        }
        const x = V[i][k], y = V[j][k];
        V[i][k] = c*x-s*y;
        V[j][k] = s*x+c*y;
      }
      changed = true;
    }
    if (!changed) return V.map((v,j) => ({v,q2:A[j][j]})).sort((a,b) => b.q2-a.q2);
  }
  throw new RangeError('transverse eigenproblem unresolved');
}

function basis(slab,w,width,n,odd) {
  const {n_core:c,n_clad:s,thickness_nm:d} = slab;
  const harmonics = array(n,j => 2*j+(odd ? 2 : 1));
  const a = Math.PI*d/(2*width);
  // Normalized cosines (even) or sines (odd) vanishing at ±width/2.
  const matrix = harmonics.map((u,i) => harmonics.map((v,j) =>
    (i===j ? s*s-(w*u/(2*width))**2 : 0)
    + (c*c-s*s)*d/width*(sinc((u-v)*a)+(odd ? -1 : 1)*sinc((u+v)*a))));
  return eigen(matrix).map(({v,q2},j) => {
    // Choose positive central value for even modes or slope for odd modes.
    const central = odd ? dot(v,harmonics) : v.reduce((x,y) => x+y,0);
    const q = Math.sqrt(Math.abs(q2));
    return {v:central<0 ? v.map(x => -x) : v,order:2*j+Number(odd),
      q:q2>=0 ? [q,0] : [0,q],
      kind:q2<=0 ? 'evanescent' : q2>s*s ? 'guided' : 'box'};
  });
}

function linear(A,b) {
  const n = A.length;
  const M = A.map((row,i) => [...row,b[i]]);
  const scale = Math.sqrt(Math.max(...A.flat().map(norm)));
  for (let i=0;i<n;i++) {
    let p=i;
    for (let j=i+1;j<n;j++) if (norm(M[j][i])>norm(M[p][i])) p=j;
    [M[i],M[p]] = [M[p],M[i]];
    if (!(Math.sqrt(norm(M[i][i]))>scale*1e-13)) throw new RangeError('unresolved matching pivot');
    for (let j=i+1;j<n;j++) {
      const f = div(M[j][i],M[i][i]);
      for (let k=i+1;k<=n;k++) M[j][k] = sub(M[j][k],mul(f,M[i][k]));
    }
  }
  const x = [];
  for (let i=n-1;i>=0;i--) {
    let r = M[i][n];
    for (let j=i+1;j<n;j++) r = sub(r,mul(M[i][j],x[j]));
    x[i] = div(r,M[i][i]);
  }
  return x;
}

function match(left,right,w,width,n,order) {
  const odd = order%2===1;
  if ((2*n-(odd ? 0 : 1))*w/(2*width) <= Math.max(left.n_core,right.n_core)) {
    throw new RangeError('increase terms to include evanescent harmonics');
  }
  const L = basis(left,w,width,n,odd), Rm = basis(right,w,width,n,odd);
  const input = L[Math.floor(order/2)];
  if (!(input.q[0]>1e-8) || (left.n_core>left.n_clad && input.kind!=='guided')) {
    throw new RangeError('incident mode is not resolved as propagating and guided');
  }
  const O = L.map(l => Rm.map(r => dot(l.v,r.v)));
  // Continuity of Ey and its normal derivative. Eliminate reflected fields.
  const A = L.map((l,i) => Rm.map((r,j) =>
    l.q.map((x,k) => (x+r.q[k])*O[i][j])));
  const b = L.map(l => [l===input ? 2*input.q[0] : 0,0]);
  const t = linear(A,b);
  const r = O.map((row,i) => [0,1].map(k =>
    row.reduce((s,v,j) => s+v*t[j][k],0) - Number(L[i]===input && k===0)));
  const residual = A.map((row,i) => row.reduce((s,z,j) => sub(s,mul(z,t[j])),b[i]));
  function channels(set,coeff) {
    return set.map(({order,kind,q},i) => {
      const amplitude = q[0]>0 ? coeff[i].map(x => x*Math.sqrt(q[0]/input.q[0])) : null;
      return {order,kind,q,field:coeff[i],amplitude,power:amplitude ? norm(amplitude) : 0};
    });
  }
  const reflected = channels(L,r), transmitted = channels(Rm,t);
  const sum = (rows,kind) => rows.reduce((s,p) => s+(!kind || p.kind===kind ? p.power : 0),0);
  const R = sum(reflected), T = sum(transmitted);
  const guided_R = sum(reflected,'guided'), guided_T = sum(transmitted,'guided');
  const box_power = sum(reflected,'box')+sum(transmitted,'box');
  const residual_relative = Math.sqrt(residual.reduce((s,z) => s+norm(z),0))/(2*input.q[0]);
  if (![R,T,residual_relative].every(Number.isFinite)) throw new RangeError('unresolved matching');
  return {terms:n,width_nm:width,reflected,transmitted,R,T,guided_R,guided_T,box_power,
    balance_error:1-R-T,residual_relative,incident_n_eff:input.q[0],
    nearest_cutoff_q:Math.min(...L.concat(Rm).map(m => Math.hypot(...m.q)))};
}

// Independent open-slab TE estimate. Integrate the core region by midpoint
// quadrature and integrate the product of both exterior exponentials exactly.
function estimate(left,right,w,order) {
  if ([left,right].some(s => s.n_core===s.n_clad)) return null;
  const a = Math.max(left.thickness_nm,right.thickness_nm)/2;
  function profile(s) {
    const m = modes({...s,wavelength_nm:w,polarization:'TE',x_nm:[],launch:undefined})
      .modes.find(v => v.order===order);
    if (!m) return null;
    const h = s.thickness_nm/2;
    const f = order%2 ? Math.sin : Math.cos;
    const decay = m.w/h;
    return {n:m.n_eff,decay,at:x => x<=h ? f(m.u*x/h) : f(m.u)*Math.exp(-decay*(x-h))};
  }
  const l = profile(left), r = profile(right);
  if (!l || !r) return null;
  function integral(p,q,count) {
    let sum = 0;
    for (let i=0;i<count;i++) {
      const x = a*(i+0.5)/count;
      sum += p.at(x)*q.at(x);
    }
    return sum*a/count+p.at(a)*q.at(a)/(p.decay+q.decay);
  }
  const overlap = count => integral(l,r,count)/Math.sqrt(integral(l,l,count)*integral(r,r,count));
  const eta = overlap(1024);
  const R = ((l.n-r.n)/(l.n+r.n))**2;
  const T = (1-R)*eta**2;
  return {incident_n_eff:l.n,exit_n_eff:r.n,overlap:eta,overlap_delta:Math.abs(eta-overlap(512)),
    R,T,unassigned:1-R-T};
}

// Independent continuum-in-x cutoff condition at beta=0 in the same
// Dirichlet box. At the right core edge let f=Ey and g=Ey'/k0.
// The outer solution vanishes at the wall iff g sin(v) + s f cos(v)=0,
// v = pi*s*(W-d)/w. Consecutive same-parity cutoffs are w/s apart.
function cutoffs(slab,w,odd,lo,hi) {
  const {n_core:c,n_clad:s,thickness_nm:d} = slab;
  const u = Math.PI*c*d/w;
  const f = odd ? Math.sin(u) : Math.cos(u);
  const g = c*(odd ? Math.cos(u) : -Math.sin(u));
  const period = w/s;
  const offset = d+period*Math.atan2(-s*f,g)/Math.PI;
  const first = Math.ceil((lo-offset)/period);
  const last = Math.floor((hi-offset)/period);
  return array(Math.max(0,last-first+1),j => offset+(first+j)*period);
}

function sweep(widths,left,right,w,width,n,order) {
  if (!Array.isArray(widths) || widths.length<3 || !widths.every((W,j) =>
      positive(W) && W>Math.max(left.thickness_nm,right.thickness_nm) && (!j || W>widths[j-1]))) {
    throw new RangeError('supply at least three increasing window widths exceeding both slab thicknesses');
  }
  const odd = order%2===1;
  const metrics = ['R','T','guided_R','guided_T','box_power'];
  const rows = widths.map(W => {
    // Preserve the maximum transverse spatial frequency to integer rounding.
    const shift = odd ? 0 : 1;
    const N = Math.max(2,Math.ceil(((2*n-shift)*(W/width)+shift)/2));
    const extra = Math.ceil(1.25*N);
    if (extra>64 || order>=2*N) throw new RangeError('window sweep exceeds available basis sizes');
    function point(terms) {
      try {
        const m = match(left,right,w,W,terms,order);
        const {R,T,guided_R,guided_T,box_power,residual_relative,balance_error,nearest_cutoff_q} = m;
        const count = rows => rows.filter(x => x.kind==='box').length;
        return {terms,status:'solved',R,T,guided_R,guided_T,box_power,
          residual_relative,balance_error,nearest_cutoff_q,
          left_box_count:count(m.reflected),right_box_count:count(m.transmitted)};
      } catch (e) {
        if (!(e instanceof RangeError)) throw e;
        return {terms,status:'unresolved',reason:e.message};
      }
    }
    return {width_nm:W,primary:point(N),refined:point(extra)};
  });
  const complete = rows.every(r => r.primary.status==='solved' && r.refined.status==='solved');
  const summary = {};
  if (complete) {
    for (const key of metrics) {
      const values = rows.map(r => r.primary[key]);
      const min = Math.min(...values), max = Math.max(...values);
      summary[key] = {min,max,span:max-min,
        min_width_nm:widths[values.indexOf(min)],max_width_nm:widths[values.indexOf(max)],
        max_basis_delta:Math.max(...rows.map(r => Math.abs(r.primary[key]-r.refined[key])))};
    }
  }
  const crossings = slab => cutoffs(slab,w,odd,widths[0],widths.at(-1));
  return {rows,complete,summary:complete ? summary : null,
    left_cutoffs_nm:crossings(left),right_cutoffs_nm:crossings(right)};
}

module.exports = function facet(input) {
  const {wavelength_nm:w,width_nm:width,terms:n,left,right,order=0,refine=false,polarization='TE'} = input;
  if (!positive(w) || !positive(width) || !Number.isInteger(n) || n<2 || n>(refine ? 32 : 64) ||
      !Number.isInteger(order) || order<0 || order>=2*n || typeof refine!=='boolean' || polarization!=='TE') {
    throw new RangeError('need TE, positive vacuum wavelength and width, valid order and basis size');
  }
  for (const s of [left,right]) {
    if (!positive(s?.n_clad) || !positive(s.n_core) || s.n_core<s.n_clad ||
        !positive(s.thickness_nm) || s.thickness_nm>=width) {
      throw new RangeError('require real symmetric slab with n_core >= n_clad and positive thickness below box width');
    }
  }
  const result = {method:'finite-box-TE-mode-matching',wavelength_nm:w,order,
    ...match(left,right,w,width,n,order),approximate_fresnel:estimate(left,right,w,order)};
  if (refine) {
    result.checks = [[width,2*n],[2*width,2*n]].map(([W,N]) => {
      const m = match(left,right,w,W,N,order);
      const {R,T,guided_R,guided_T,box_power,residual_relative,balance_error} = m;
      return {width_nm:W,terms:N,R,T,guided_R,guided_T,box_power,residual_relative,balance_error,
        delta_R:Math.abs(R-result.R),delta_guided_T:Math.abs(guided_T-result.guided_T)};
    });
  }
  if (input.window_widths_nm!==undefined) {
    result.window_sweep = sweep(input.window_widths_nm,left,right,w,width,n,order);
  }
  return result;
};
