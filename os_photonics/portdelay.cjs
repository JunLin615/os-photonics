'use strict';

const portdata = require('./portdata.cjs');
const multiport = require('./multiport.cjs');
const array = (n,f) => Array.from({length:n},(_,i) => f(i));
const matrix = (n,f) => array(n,i => array(n,j => f(i,j)));
const add = ([a,b],[c,d]) => [a+c,b+d];
const sub = ([a,b],[c,d]) => [a-c,b-d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const scale = ([a,b],s) => [a*s,b*s];
const conj = ([r,q]) => [r,-q];
const norm = A => Math.hypot(...A.flat(2));
const finite = Number.isFinite;
const named = s => typeof s==='string' && s.trim().length>0;
const complex = z => Array.isArray(z) && z.length===2 && z.every(finite);

// Complex Hermitian Jacobi rotations. Rephase the second column to
// make the active off-diagonal real, then rotate the two columns.
function eigen(H) {
  const n = H.length;
  const A = H.map(row => row.slice());
  const V = matrix(n,(i,j) => [Number(i===j),0]);
  const threshold = 32*Number.EPSILON*norm(H);
  for (let sweep=0;sweep<60;sweep++) {
    let changed = false;
    for (let i=0;i<n;i++) for (let j=i+1;j<n;j++) {
      const mag = Math.hypot(...A[i][j]);
      if (mag<=threshold) continue;
      const phase = scale(conj(A[i][j]),1/mag);
      const tau = (A[j][j][0]-A[i][i][0])/(2*mag);
      const t = (tau<0 ? -1 : 1)/(Math.abs(tau)+Math.hypot(1,tau));
      const c = 1/Math.hypot(1,t), s = c*t;
      function rotate(row) {
        const x = row[i], y = mul(row[j],phase);
        row[i] = sub(scale(x,c),scale(y,s));
        row[j] = add(scale(x,s),scale(y,c));
      }
      for (let k=0;k<n;k++) {
        if (k!==i && k!==j) {
          rotate(A[k]);
          A[i][k] = conj(A[k][i]);
          A[j][k] = conj(A[k][j]);
        }
        rotate(V[k]);
      }
      A[i][i] = [A[i][i][0]-t*mag,0];
      A[j][j] = [A[j][j][0]+t*mag,0];
      A[i][j] = A[j][i] = [0,0];
      changed = true;
    }
    if (!changed) {
      return A.map((row,j) => ({delay_fs:row[j][0],incident:V.map(r => r[j])}))
        .sort((a,b) => a.delay_fs-b.delay_fs);
    }
  }
  throw new RangeError('unresolved proper delay eigenproblem');
}

// Lagrange derivative at omega=0 for samples expressed relative to center.
// Differences from S0 cancel the constant term before multiplication.
function smith(rows,center,offsets,details) {
  const {S,omega} = rows[center];
  const n = S.length;
  const weights = offsets.map(i => {
    const x = rows[center+i].omega-omega;
    let w = 1/x;
    for (const j of offsets) {
      if (j===i) continue;
      const y = rows[center+j].omega-omega;
      w *= -y/(x-y);
    }
    return w;
  });
  const dS = matrix(n,(i,j) => offsets.reduce((sum,offset,k) => {
    const delta = sub(rows[center+offset].S[i][j],S[i][j]);
    return add(sum,scale(delta,weights[k]));
  },[0,0]));
  const Q = matrix(n,(i,j) => {
    const [r,q] = S.reduce((sum,row,k) => add(sum,mul(conj(row[i]),dS[k][j])),[0,0]);
    return [q,-r];
  });
  if (!finite(norm(Q))) throw new RangeError('unresolved angular-frequency derivative');
  if (details) {
    const c0=-weights.reduce((a,b)=>a+b,0);
    details.dError=offsets.reduce((s,o,k)=>s+Math.abs(weights[k])*rows[center+o].eps,
      Math.abs(c0)*rows[center].eps);
    details.dNorm=norm(dS);
  }
  return Q;
}

// Feed the existing plane-shift kernel only propagation metadata. The
// known lead is differentiated analytically, never by differencing the
// potentially undersampled shifted scattering table.
function prepareShift(input,n) {
  const p=input.plane_shift;
  if (p===undefined) return null;
  if (!p||typeof p!=='object'||p.samples!==undefined) throw new RangeError('need plane_shift settings');
  const rows=input.samples.map(row=>{
    const {S,wavelength_nm}=row;
    const r={wavelength_nm,S};
    for (const key of ['beta_rad_m','beta_error_rad_m','extension_error_nm',
      'alpha_power_m_inv','alpha_error_power_m_inv','group_index','group_index_error']) {
      r[key]=row[key]===undefined?p[key]:row[key];
      if (key.startsWith('alpha')&&r[key]!==undefined&&
          (!Array.isArray(r[key])||r[key].some(x=>x!==0)))
        throw new RangeError('plane delay shift requires lossless matched leads');
    }
    for (const key of ['group_index','group_index_error','extension_error_nm']) {
      if (key!=='group_index'&&r[key]===undefined) r[key]=array(n,()=>0);
      if (!Array.isArray(r[key])||r[key].length!==n||
          !r[key].every(v=>finite(v)&&(key==='group_index'||v>=0)))
        throw new RangeError('invalid '+key);
    }
    return r;
  });
  const table=portdata({channels:input.channels,source:input.source,
    reference_planes_nm:input.reference_planes_nm,propagation_source:p.propagation_source,
    target_planes_nm:p.target_planes_nm,outward_sign:p.outward_sign,samples:rows});
  return {rows,table};
}

function planeResult(shift,i,H,S,stencilError,eps,sNorm) {
  const {table,rows}=shift,n=S.length;
  const {group_index:g,group_index_error:dg,extension_error_nm:dl}=rows[i];
  const {S:moved,factors,beta_rad_m}=table.samples[i];
  const D=factors.map(({phase_rad:p})=>[Math.cos(p),Math.sin(p)]);
  const delays=table.extension_nm.map((x,k)=>x*g[k]/299.792458);
  const limits=table.extension_nm.map((x,k)=>{
    const t=[x-dl[k],x+dl[k]].flatMap(l=>[g[k]-dg[k],g[k]+dg[k]].map(a=>l*a/299.792458));
    return [Math.min(...t),Math.max(...t)];
  });
  // For matched lossless leads, Q' = D†(H + T + S† T S) D.
  // Increasing any diagonal entry of T adds a PSD matrix.
  function shifted(t) {
    const M=matrix(n,(r,c)=>S.reduce((acc,row,k)=>
      add(acc,scale(mul(conj(row[r]),row[c]),t[k])),add(H[r][c],[r===c?t[r]:0,0])));
    if (!finite(norm(M))) throw new RangeError('unresolved shifted Q');
    return M;
  }
  const M=shifted(delays);
  const Q_fs=matrix(n,(r,c)=>mul(mul(conj(D[r]),M[r][c]),D[c]));
  const vectors=eigen(Q_fs);
  const lower=eigen(shifted(limits.map(v=>v[0])));
  const upper=eigen(shifted(limits.map(v=>v[1])));
  const error=stencilError+Math.max(...limits.flat().map(Math.abs))*eps*(2*sNorm+eps);
  const intervals=lower.map((v,k)=>[v.delay_fs-error,upper[k].delay_fs+error]);
  if (!finite(error)||!intervals.flat().every(finite)) throw new RangeError('unresolved delay limits');
  return {reference_planes_nm:table.reference_planes_nm,extension_nm:table.extension_nm,
    propagation_source:table.propagation_source,group_index:g,group_index_error:dg,
    extension_error_nm:dl,beta_rad_m,factors,lead_delay_fs:delays,lead_intervals_fs:limits,
    S:moved,Q_fs,proper_delays_fs:vectors.map(v=>v.delay_fs),
    incident_eigenchannels:vectors.map(v=>v.incident),
    alignment_error_fs:error,proper_delay_intervals_fs:intervals};
}

module.exports = function portdelay(input) {
  const {channels,reference_planes_nm,source,samples,tolerance=1e-9,
    step_limit=Math.SQRT2} = input;
  const n = channels?.length;
  const vector = (v,test) => Array.isArray(v) && v.length===n && v.every(test);
  if (!vector(channels,named) || n<1 || n>32 || new Set(channels).size!==n ||
      !vector(reference_planes_nm,finite) || !named(source) || !Array.isArray(samples) ||
      samples.length<5 || !finite(tolerance) || tolerance<0 ||
      !finite(step_limit) || step_limit<=0 || step_limit>2) {
    throw new TypeError('require channels, reference planes, source, at least five samples and valid limits');
  }
  function diagnostics(S,wavelength_nm) {
    const trials = channels.map((_,j) => ({
      incident:channels.map((_,i) => [Number(i===j),0]),outgoing:S.map(row => row[j])
    }));
    return multiport({source,wavelength_nm,channels,tolerance,trials});
  }

  const tracked=samples.some(r=>r.phase_only_error!==undefined);
  const rows = samples.map((row,k) => {
    const {S,wavelength_nm:w} = row;
    if (!finite(w) || w<=0 || (k && w<=samples[k-1].wavelength_nm) ||
        !vector(S,r => vector(r,complex))) throw new RangeError('need increasing wavelengths and complex square S');
    for (const key of ['channels','reference_planes_nm']) {
      if (key in row && JSON.stringify(row[key])!==JSON.stringify(input[key])) {
        throw new RangeError('inconsistent modal basis or reference plane');
      }
    }
    const omega = 2*Math.PI*299.792458/w;
    const {unitarity_error,unitary} = diagnostics(S,w);
    let eps=0;
    if (tracked) {
      if (!named(row.error_source)||!vector(row.phase_only_error,r=>vector(r,e=>finite(e)&&e>=0)))
        throw new RangeError('all rows need phase_only_error matrices and error_source');
      if (['reference_source','reference_wavelength_nm','port_ids','spacing_nm','reference_bounds'].some(k=>
          JSON.stringify(row[k])!==JSON.stringify(samples[0][k])))
        throw new RangeError('inconsistent alignment anchor');
      eps=Math.hypot(...row.phase_only_error.flat());
    }
    return {wavelength_nm:w,omega,S,unitarity_error,unitary,eps};
  });
  const steps = rows.slice(1).map(({S,omega,wavelength_nm},j) => {
    const gap = rows[j].omega-omega;
    if (!finite(gap) || !(gap>32*Number.EPSILON*rows[j].omega)) {
      throw new RangeError('unresolved frequency spacing');
    }
    const change = matrix(n,(i,k) => sub(S[i][k],rows[j].S[i][k]));
    return {gap_rad_per_fs:gap,half_turn_fs:Math.PI/gap,
      spectral_change:Math.sqrt(diagnostics(change,wavelength_nm).max_power_gain)};
  });
  const shift=prepareShift(input,n);
  const centers = array(rows.length-4,j => {
    const i = j+2;
    const details={};
    const Q = smith(rows,i,[-2,-1,1,2],details);
    const short = smith(rows,i,[-1,1]);
    const wide = smith(rows,i,[-2,2]);
    const diff = (A,B) => norm(matrix(n,(r,c) => sub(A[r][c],B[r][c])));
    const H = matrix(n,(r,c) => scale(add(Q[r][c],conj(Q[c][r])),0.5));
    const invalid = rows.slice(j,j+5).some(row => !row.unitary);
    const large = steps.slice(j,j+4).some(s => s.spectral_change>=step_limit);
    const status = invalid ? 'nonunitary' : large ? 'large_frequency_step' : 'sampled';
    const vectors = status==='sampled' ? eigen(H) : null;
    const eps=rows[i].eps,sNorm=Math.sqrt(1+tolerance);
    const error=(sNorm+eps)*details.dError+eps*details.dNorm;
    if (tracked&&!finite(error)) throw new RangeError('unresolved phase alignment bound');
    return {
      ...(tracked?{alignment_error_fs:vectors?error:null}:{}),
      ...(shift?{shifted:vectors?planeResult(shift,i,H,rows[i].S,error,eps,sNorm):null}:{}),
      wavelength_nm:rows[i].wavelength_nm,omega_rad_per_fs:rows[i].omega,status,
      antihermitian_fs:diff(Q,H),step_delta_fs:diff(short,wide),
      stencil_delta_fs:diff(Q,short),raw_Q_fs:Q,Q_fs:vectors ? H : null,
      proper_delays_fs:vectors ? vectors.map(v => v.delay_fs) : null,
      incident_eigenchannels:vectors ? vectors.map(v => v.incident) : null
    };
  });
  return {method:'wigner-smith-complex-frequency-stencil',channels,reference_planes_nm,
    source,tolerance,step_limit,steps,centers,
    ...(tracked?{alignment_error_sources:samples.map(s=>s.error_source)}:{}),
    checks:rows.map(({wavelength_nm,unitary,unitarity_error}) => ({wavelength_nm,unitary,unitarity_error}))};
};
