'use strict';

const multiport = require('./multiport.cjs');
const finite = Number.isFinite;
const positive = x => finite(x) && x>0;
const nonnegative = x => finite(x) && x>=0;
const named = x => typeof x==='string' && x.trim().length>0;
const complex = z => Array.isArray(z) && z.length===2 && z.every(finite);

// Identity launches give exactly the supplied columns. Reuse the modal
// singular-value diagnostics without interpreting them as calibration data.
function inspect(S,channels,wavelength_nm,source,tolerance) {
  const trials = channels.map((_,j) => ({
    incident:channels.map((_,i) => [Number(i===j),0]),outgoing:S.map(row => row[j])
  }));
  const {max_power_gain,min_power_gain,reciprocity_error,unitarity_error,
    worst_incident,passive,reciprocal,unitary} = multiport({channels,wavelength_nm,source,tolerance,trials});
  return {max_power_gain,min_power_gain,reciprocity_error,unitarity_error,
    worst_incident,passive,reciprocal,unitary};
}


// Each fixture uses local order [instrument, device], including the
// right-hand fixture. Recover device-side launches before fitting S.
function removeFixtures(input,common,vector) {
  const {fixtures,coupled_fixture:joint,S:M,channels,wavelength_nm:w,absolute_error:e,source,tolerance}=input;
  const n=channels.length;
  const pair=v=>Array.isArray(v)&&v.length===2;
  if (input.samples!==undefined||!positive(w)||!nonnegative(e)||
      !vector(M,row=>vector(row,complex))||
      ['beta_rad_m','alpha_power_m_inv','beta_error_rad_m','alpha_error_power_m_inv',
        'extension_error_nm'].some(k=>input[k]!==undefined))
    throw new TypeError('need single S and hard measurement error without matched-line parameters');
  if (joint!==undefined) return removeCoupled(input,common);
  if (!vector(fixtures,(f,i)=>named(f?.source)&&f.channel===channels[i]&&f.wavelength_nm===w&&
        nonnegative(f.absolute_error)&&pair(f.reference_planes_nm)&&
        f.reference_planes_nm[0]===common.original_planes_nm[i]&&
        f.reference_planes_nm[1]===common.reference_planes_nm[i]&&
        pair(f.S)&&f.S.every(row=>pair(row)&&row.every(complex))))
    throw new TypeError('need single S, hard errors and one aligned instrument-first two-port fixture per channel');
  const mag=z=>Math.hypot(...z);
  const info={...common,method:'calibrated-fixture-removal',wavelength_nm:w,fixtures,
    measured_S:M,absolute_error:e,before:inspect(M,channels,w,source,tolerance)};
  const unresolved=reason=>({...info,status:'unresolved',reason,S:null});
  for (const f of fixtures) {
    const floor=64*Number.EPSILON*Math.max(1,...f.S.flat().map(mag));
    if (Math.min(mag(f.S[0][1]),mag(f.S[1][0]))<=f.absolute_error+floor)
      return unresolved('fixture transmission may vanish');
  }
  const waves=M.map((row,i)=>{
    const {S:[[outside,back],[forward,inside]],absolute_error:d}=fixtures[i];
    const t=mag(back),r=mag(inside);
    return row.map(([x,y],j)=>{
      const same=i===j;
      const a=(x-(same?outside[0]:0))/t,b=(y-(same?outside[1]:0))/t;
      const u=back[0]/t,v=back[1]/t;
      const B=[a*u+b*v,b*u-a*v];
      const A=[(same?forward[0]:0)+inside[0]*B[0]-inside[1]*B[1],
               (same?forward[1]:0)+inside[0]*B[1]+inside[1]*B[0]];
      const dB=(e+(same?d:0)+d*mag(B))/(t-d);
      const dA=(same?d:0)+r*dB+d*(mag(B)+dB);
      if (!complex(A)||!complex(B)||!finite(dA)||!finite(dB))
        throw new RangeError('unresolved fixture or power scale');
      return {A,B,dA,dB};
    });
  });
  const matrix=k=>waves.map(row=>row.map(z=>z[k]));
  const A=matrix('A'),B=matrix('B');
  const dA=Math.hypot(...matrix('dA').flat()),dB=Math.hypot(...matrix('dB').flat());
  return recover(info,A,B,dA,dB);
}

function recover(info,A,B,dA,dB) {
  const {channels,wavelength_nm:w,source,tolerance}=info;
  const n=channels.length;
  if (!finite(dA)||!finite(dB)) throw new RangeError('unresolved wave error scale');
  const design=inspect(A,channels,w,source,tolerance);
  const min=Math.sqrt(design.min_power_gain),max=Math.sqrt(design.max_power_gain);
  Object.assign(info,{min_launch_singular_value:min,launch_error_bound:dA,return_error_bound:dB});
  if (!(min>dA+64*n*Number.EPSILON*Math.max(1,max)))
    return {...info,status:'unresolved',S:null,reason:'device launches not resolved within error'};
  const trials=channels.map((_,j)=>({incident:A.map(row=>row[j]),outgoing:B.map(row=>row[j])}));
  const fit=multiport({channels,wavelength_nm:w,source,tolerance,trials});
  const after=inspect(fit.S,channels,w,source,tolerance);
  // (S_true - S_fit)(A + delta A) = B - S_fit A + delta B - S_fit delta A.
  const residual=Math.sqrt(fit.residual_W_m);
  const error=(residual+dB+Math.sqrt(after.max_power_gain)*dA)/(min-dA);
  if (!finite(error)) throw new RangeError('unresolved fixture error bound');
  return {...info,status:'solved',S:fit.S,after,condition_number:fit.condition_number,
    fit_residual_frobenius:residual,S_error_frobenius_bound:error};
}


// Keep instrument-side witnesses for every normalized mode. In
// particular the columns of G† are device-side output analyzers,
// not columns of G and not an assumed minimum-norm return field.
function visibleModes(R,G,F,L,M,e,calibrationError) {
  if (calibrationError!==0)
    return {status:'unresolved',reason:'uncertain fixture subspaces',projected_S:null};
  const n=M.length,cut=256*n*Number.EPSILON;
  const conj=([x,y])=>[x,-y];
  const add=([x,y],[a,b])=>[x+a,y+b];
  const sub=([x,y],[a,b])=>[x-a,y-b];
  const mul=([x,y],[a,b])=>[x*a-y*b,y*a+x*b];
  const norm=v=>Math.hypot(...v.flat());
  const one=v=>v.reduce((s,z)=>s+Math.hypot(...z),0);
  const dot=(x,y)=>x.reduce((s,z,i)=>add(s,mul(z,y[i])),[0,0]);
  const trans=A=>A[0].map((_,i)=>A.map(row=>row[i]));
  const Y=M.map((row,i)=>row.map((z,j)=>sub(z,R[i][j])));
  function span(columns) {
    const pool=columns.map((v,i)=>({v,w:columns.map((_,j)=>[Number(i===j),0])}));
    const limit=cut*Math.max(1,...columns.map(norm));
    const basis=[];
    while (pool.length) {
      pool.sort((a,b)=>norm(b.v)-norm(a.v));
      const {v,w}=pool.shift(),length=norm(v);
      if (length<=limit) break;
      const normalize=([x,y])=>[x/length,y/length];
      const mode=v.map(normalize),witness=w.map(normalize);
      basis.push({mode,witness});
      for (const p of pool) for (let k=0;k<2;k++) {
        const coeff=dot(mode.map(conj),p.v);
        p.v=p.v.map((z,i)=>sub(z,mul(mode[i],coeff)));
        p.w=p.w.map((z,i)=>sub(z,mul(witness[i],coeff)));
      }
    }
    return basis;
  }
  const outputs=span(G.map(row=>row.map(conj)));
  const observed=outputs.map(q=>trans(Y).map(y=>dot(q.witness.map(conj),y)));
  const output_bounds=outputs.map(q=>e*one(q.witness));
  const data={outputs,observed,output_bounds,numerical_cutoff:cut};
  const stop=reason=>({...data,status:'unresolved',reason,projected_S:null});
  // Test whether each L row is spanned by G's rows. Only then can
  // L B be formed from the visible output coefficients alone.
  function project(row) {
    const weights=outputs.map(q=>dot(row,q.mode));
    const residual=row.map((z,j)=>sub(z,dot(weights,outputs.map(q=>conj(q.mode[j])))));
    const prediction=row.map((_,j)=>dot(weights,observed.map(y=>y[j])));
    return {residual:norm(residual),prediction};
  }
  const returns=L.map(project);
  data.hidden_feedback_norm=Math.hypot(...returns.map(v=>v.residual));
  if (!observed.every(row=>row.every(complex))||!output_bounds.every(finite)||
      !finite(data.hidden_feedback_norm)) throw new RangeError('unresolved observable scale');
  const floor=cut*Math.max(1,Math.hypot(...Y.flat(2)));
  for (const [i,row] of G.entries()) {
    const predicted=project(row).prediction;
    const error=e+outputs.reduce((s,q,k)=>s+Math.hypot(...dot(row,q.mode))*output_bounds[k],0);
    if (predicted.some((z,j)=>Math.hypot(...sub(z,Y[i][j]))>floor+error))
      return stop('measurement outside fixture return range');
  }
  if (data.hidden_feedback_norm>cut*Math.max(1,Math.hypot(...L.flat(2))))
    return stop('unseen returns can alter device launches');
  if (e>0&&L.some(row=>norm(row)>0))
    return stop('measurement uncertainty changes the excitation basis');
  const A=F.map((row,i)=>row.map((z,j)=>add(z,returns[i].prediction[j])));
  const inputs=span(trans(A));
  data.inputs=inputs;
  if (!inputs.length||!outputs.length) return stop('empty input or output subspace');
  const projected_S=observed.map(row=>inputs.map(p=>dot(row,p.witness)));
  const absolute_error_bounds=output_bounds.map(x=>inputs.map(p=>x*one(p.witness)));
  // Check all instrument columns, including redundant launches.
  const residualFloor=cut*Math.max(1,Math.hypot(...observed.flat(2)));
  for (const [j,a] of trans(A).entries()) {
    const coeff=inputs.map(p=>dot(p.mode.map(conj),a));
    for (const [i,row] of projected_S.entries()) {
      const error=absolute_error_bounds[i].reduce((s,v,k)=>s+v*Math.hypot(...coeff[k]),output_bounds[i]);
      if (Math.hypot(...sub(observed[i][j],dot(row,coeff)))>residualFloor+error)
        return stop('inconsistent return on the launch span');
    }
  }
  if (!projected_S.every(row=>row.every(complex))||!absolute_error_bounds.flat().every(finite))
    throw new RangeError('unresolved observable scale');
  return {...data,status:'projected',projected_S,absolute_error_bounds};
}

// Full calibrated joint fixture with instrument channels first and
// device channels second. One instrument channel per device channel.
function removeCoupled(input,common) {
  const {coupled_fixture:f,S:M,wavelength_nm:w,absolute_error:e,channels:old,source,tolerance}=input;
  const n=old.length,planes=common.original_planes_nm.concat(common.reference_planes_nm);
  const full=(v,test)=>Array.isArray(v)&&v.length===2*n&&v.every(test);
  if (n>16||input.fixtures!==undefined||!named(f?.source)||f.wavelength_nm!==w||
      !nonnegative(f.absolute_error)||!full(f.channels,named)||new Set(f.channels).size!==2*n||
      old.some((v,j)=>f.channels[j]!==v)||!full(f.reference_planes_nm,(v,j)=>v===planes[j])||
      !full(f.S,row=>full(row,complex)))
    throw new TypeError('need one sourced coupled fixture with two ordered blocks of 1..16 ports');
  const channels=f.channels.slice(n);
  const block=(i,j)=>f.S.slice(i,i+n).map(row=>row.slice(j,j+n));
  const R=block(0,0),G=block(0,n),F=block(n,0),L=block(n,n);
  const singular=X=>{
    const {max_power_gain,min_power_gain}=inspect(X,old,w,source,tolerance);
    return {min:Math.sqrt(min_power_gain),max:Math.sqrt(max_power_gain)};
  };
  const back=singular(G),forward=singular(F),d=n*f.absolute_error;
  const info={...common,method:'coupled-fixture-removal',channels,original_channels:old,
    coupled_fixture:f,wavelength_nm:w,measured_S:M,absolute_error:e,
    before:inspect(M,old,w,source,tolerance),fixture_diagnostics:inspect(f.S,f.channels,w,f.source,tolerance),
    forward_singular_values:forward,reverse_singular_values:back,block_error_bound:d};
  if (![back,forward].every(s=>s.min>d+64*n*Number.EPSILON*Math.max(1,s.max)))
    return {...info,status:'unresolved',reason:'fixture transmission subspace not resolved',S:null,
      observable:visibleModes(R,G,F,L,M,e,f.absolute_error)};
  // G B = M - R. multiport fits Y = X S^T on rows, hence the
  // transpose here is intentional and must not conjugate the phases.
  const trials=G.map((row,i)=>({incident:row,outgoing:M[i].map(([x,y],j)=>
    [x-R[i][j][0],y-R[i][j][1]])}));
  const fit=multiport({channels,source,wavelength_nm:w,tolerance,trials});
  const B=fit.S.map((_,i)=>fit.S.map(row=>row[i]));
  const A=F.map((row,i)=>row.map(([x,y],j)=>{
    for (let k=0;k<n;k++) {
      const [a,b]=L[i][k],[u,v]=B[k][j];
      x+=a*u-b*v;
      y+=a*v+b*u;
    }
    return [x,y];
  }));
  const bNorm=Math.hypot(...B.flat(2));
  const residual=Math.sqrt(fit.residual_W_m);
  const dB=(residual+n*e+d+d*bNorm)/(back.min-d);
  const dA=d+singular(L).max*dB+d*(bNorm+dB);
  return recover({...info,reverse_fit_residual_frobenius:residual},A,B,dA,dB);
}

module.exports = function portdata(input) {
  const {channels,source,propagation_source,reference_planes_nm:old,
    target_planes_nm:target,outward_sign:sign,tolerance=1e-10} = input;
  const n = channels?.length;
  const vector = (v,test) => Array.isArray(v) && v.length===n && v.every(test);
  if (!vector(channels,named) || n<1 || n>32 || new Set(channels).size!==n ||
      !vector(old,finite) || !vector(target,finite) || !vector(sign,x => x===1 || x===-1) ||
      !named(source) || !named(propagation_source) || !nonnegative(tolerance)) {
    throw new TypeError('require 1..32 distinct channels, both sources, reference and target planes and outward signs');
  }
  const table = input.samples!==undefined;
  if (table && (!Array.isArray(input.samples) || !input.samples.length ||
      input.S!==undefined || input.wavelength_nm!==undefined)) {
    throw new TypeError('use either single S with wavelength_nm or a nonempty samples array');
  }
  const extension_nm = old.map((z,j) => sign[j]*(target[j]-z));
  const common = {method:'matched-port-reference-shift',source,propagation_source,channels,
    input_kind:input.kind ?? input.input_kind ?? null,
    original_planes_nm:old,reference_planes_nm:target,outward_sign:sign,extension_nm,tolerance};

  if (input.fixtures!==undefined||input.coupled_fixture!==undefined) return removeFixtures(input,common,vector);

  function shift(row,j) {
    const {S,wavelength_nm} = row;
    if (!positive(wavelength_nm) || (j && wavelength_nm<=input.samples[j-1].wavelength_nm) ||
        !vector(S,r => vector(r,complex))) {
      throw new TypeError('need increasing positive wavelengths and square complex power-wave S');
    }
    if (table) {
      for (const key of ['channels','source','propagation_source','reference_planes_nm',
        'target_planes_nm','outward_sign','kind']) {
        if (key in row && JSON.stringify(row[key])!==JSON.stringify(input[key])) {
          throw new RangeError('inconsistent row metadata: '+key);
        }
      }
    }
    function values(name,required=false) {
      const v = row[name]===undefined ? input[name] : row[name];
      if (v===undefined && !required) return Array(n).fill(0);
      if (!vector(v,required ? positive : nonnegative)) throw new RangeError('invalid '+name);
      return v;
    }
    const beta = values('beta_rad_m',true);
    const alpha = values('alpha_power_m_inv');
    const db = values('beta_error_rad_m');
    const da = values('alpha_error_power_m_inv');
    const dl = values('extension_error_nm');
    const absolute_error = row.absolute_error===undefined ? input.absolute_error : row.absolute_error;
    if (absolute_error!==undefined && !nonnegative(absolute_error)) {
      throw new RangeError('absolute_error must be a nonnegative complex-distance bound');
    }
    const factors = extension_nm.map((value,k) => {
      const length = value*1e-9, error = dl[k]*1e-9;
      const phase = beta[k]*length;
      const log = -alpha[k]*length/2;
      const phase_error = beta[k]*error + db[k]*(Math.abs(length)+error);
      const log_error = (alpha[k]*error + da[k]*(Math.abs(length)+error))/2;
      if (![phase,log,phase_error,log_error].every(finite) || Math.abs(phase)*Number.EPSILON>=1) {
        throw new RangeError('unresolved propagation scale or phase');
      }
      return {phase_rad:phase,log_amplitude:log,phase_error_rad:phase_error,log_error};
    });
    const pairs = factors.map((a,i) => factors.map((b,k) => {
      const phase = a.phase_rad+b.phase_rad;
      const phaseBound = a.phase_error_rad+b.phase_error_rad;
      const logBound = a.log_error+b.log_error;
      const gain = Math.exp(a.log_amplitude+b.log_amplitude);
      const [r,q] = S[i][k];
      const c = Math.cos(phase), s = Math.sin(phase);
      const z = [gain*(r*c-q*s),gain*(r*s+q*c)];
      // Bound (S+e) exp(deltaLog+i deltaPhase) - S by triangle inequality.
      const error = absolute_error===undefined ? null : gain*(absolute_error*Math.exp(logBound)
        + Math.hypot(r,q)*(Math.expm1(logBound)+Math.min(2,phaseBound)));
      if (Math.abs(phase)*Number.EPSILON>=1 || !positive(gain) || !complex(z) || !finite(phaseBound) || !finite(logBound) ||
          (error!==null && !finite(error)) || (Math.hypot(r,q)>0 && Math.hypot(...z)===0)) {
        throw new RangeError('unresolved propagation, data or error scale');
      }
      return {gain,z,error};
    }));
    const matrix = key => pairs.map(r => r.map(v => v[key]));
    const shifted = matrix('z'), amplitude_factors = matrix('gain');
    return {
      wavelength_nm,S:shifted,beta_rad_m:beta,alpha_power_m_inv:alpha,factors,
      amplitude_factors,max_amplitude_factor:Math.max(...amplitude_factors.flat()),
      absolute_error_bounds:absolute_error===undefined ? null : matrix('error'),
      before:inspect(S,channels,wavelength_nm,source,tolerance),
      after:inspect(shifted,channels,wavelength_nm,source,tolerance)
    };
  }
  if (table) return {...common,samples:input.samples.map(shift)};
  return {...common,...shift(input,0)};
};
