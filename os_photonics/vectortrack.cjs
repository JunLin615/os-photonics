'use strict';

const vectorchannel=require('./vectorchannel.cjs');
const Z0=376.730313668;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const norm=v=>Math.sqrt(dot(v,v));
const positive=x=>Number.isFinite(x) && x>0;
function signature({fields:f}) {
  const row=['Ex_V_m','Ey_V_m','Hx_A_m','Hy_A_m'].flatMap((name,i)=>
    f[name].flat().map(([v])=>i<2 ? v : Z0*v));
  const length=norm(row);
  return row.map(x=>x/length);
}

function orthogonalize(rows) {
  const basis=[];
  let smallest=1;
  for (const row of rows) {
    const v=row.slice();
    for (let pass=0;pass<2;pass++) for (const u of basis) {
      const c=dot(u,v);
      for (let k=0;k<v.length;k++) v[k]-=c*u[k];
    }
    const length=norm(v);
    if (!(length>1e-7)) return null;
    smallest=Math.min(length,smallest);
    basis.push(v.map(x=>x/length));
  }
  return {basis,smallest};
}

// Cosines squared of the principal angles are eigenvalues of B B^T,
// where B is the cross Gram matrix between orthonormalized subspaces.
function angles(a,b) {
  const B=a.map(u=>b.map(v=>dot(u,v)));
  const M=B.map(r=>B.map(t=>dot(r,t)));
  for (let pass=0;pass<20;pass++) {
    for (let i=0;i<M.length;i++) for (let j=0;j<i;j++) {
      const z=M[i][j];
      if (Math.abs(z)<1e-15) continue;
      const t=(M[j][j]-M[i][i])/(2*z);
      const v=(t<0?-1:1)/(Math.abs(t)+Math.hypot(1,t));
      const c=1/Math.hypot(1,v),s=c*v;
      M[i][i]-=v*z;
      M[j][j]+=v*z;
      M[i][j]=M[j][i]=0;
      for (let k=0;k<M.length;k++) if (k!==i && k!==j) {
        const x=M[k][i], y=M[k][j];
        M[i][k]=M[k][i]=c*x-s*y;
        M[j][k]=M[k][j]=s*x+c*y;
      }
    }
  }
  return M.map((r,i)=>Math.max(0,Math.min(1,r[i]))).sort((x,y)=>x-y);
}

function match(a,b,settings) {
  if (!a.complete || !b.complete) return {status:'incomplete_basis'};
  const A=orthogonalize(a.vectors),B=orthogonalize(b.vectors);
  if (!A || !B) return {status:'dependent_basis'};
  const principal_powers=angles(A.basis,B.basis);
  const signed=a.vectors.map(u=>b.vectors.map(v=>dot(u,v)));
  const powers=signed.map(r=>r.map(x=>x*x));
  const candidates=[];
  function visit(order,score) {
    if (order.length===powers.length) candidates.push({order,score});
    else powers[order.length].forEach((x,j)=>{
      if (!order.includes(j)) visit([...order,j],score+x);
    });
  }
  visit([],0);
  candidates.sort((x,y)=>y.score-x.score);
  const best=candidates[0];
  const matches=best.order.map((j,i)=>{
    const rival=candidates.find(c=>c.order[i]!==j);
    const margin=best.score-rival.score;
    const overlap=powers[i][j];
    const status=a.clustered[i] || b.clustered[j] ? 'clustered' :
      overlap<settings.min_overlap ? 'weak_overlap' :
      margin<=settings.min_margin ? 'ambiguous_assignment' : 'matched';
    return {from:i,to:j,status,overlap,margin,sign:Math.sign(signed[i][j])};
  });
  return {status:'compared',powers,principal_powers,
    min_orthogonal_component:Math.min(A.smallest,B.smallest),matches};
}

// Local interpolation derivative of omega*n_eff at the central omega.
// Subtract the center ordinate and normalize the frequency offsets.
function derivative(w,values) {
  const mid=(w.length-1)/2, ref=w[mid];
  const offsets=w.map(x=>(ref-x)/x);
  const weights=offsets.map((x,i)=>{
    if (i===mid) return 0;
    let z=1/x;
    offsets.forEach((y,j)=>{ if (j!==mid && j!==i) z*=-y/(x-y); });
    return z;
  });
  const v=values.map((n,i)=>n-values[mid]+offsets[i]*n);
  const centerWeight=-weights.reduce((s,t)=>s+t,0);
  const amplification=Math.abs(centerWeight)+weights.reduce((s,t,i)=>s+Math.abs(t)*(1+offsets[i]),0);
  return {value:dot(weights,v),amplification};
}

module.exports=function vectortrack(input) {
  const {samples,count=2,spacing_nm,min_overlap=0.9,min_margin=0.1,
    cluster_gap_n2=1e-5,max_amplification=1e6,max_group_delta=0.01}=input;
  const nx=samples?.[0]?.index_grid?.[0]?.length,ny=samples?.[0]?.index_grid?.length;
  if (!(Array.isArray(samples) && samples.length>=5 && samples.length<=31 &&
      Number.isInteger(count) && count>=2 && count<=4 && positive(spacing_nm) &&
      positive(min_overlap) && min_overlap<=1 &&
      [cluster_gap_n2,min_margin,max_amplification,max_group_delta].every(positive)) ||
      !samples.every((s,i)=>positive(s?.wavelength_nm) && (!i || samples[i-1].wavelength_nm<s.wavelength_nm) &&
        (s.spacing_nm===undefined || s.spacing_nm===spacing_nm) && Array.isArray(s.index_grid) &&
        s.index_grid.length===ny && s.index_grid.every(row=>Array.isArray(row) && row.length===nx)))
    throw new RangeError('need 5..31 increasing wavelengths on a common grid, count 2..4 and positive thresholds');
  const settings={min_overlap,min_margin,cluster_gap_n2,max_amplification,max_group_delta};
  const rows=samples.map(({wavelength_nm,index_grid})=>{
    const result=vectorchannel({...input,wavelength_nm,index_grid,count});
    const modes=result.modes.map(({fields,...m})=>m);
    const clustered=modes.map((m,i)=>modes.some((v,j)=>i!==j &&
      Math.abs(m.n_eff**2-v.n_eff**2)<=cluster_gap_n2+result.diagnostics[i].residual_n2+
        result.diagnostics[j].residual_n2));
    return {wavelength_nm,modes,clustered,complete:modes.length===count,
      diagnostics:result.diagnostics,vectors:result.modes.map(signature)};
  });
  const steps=rows.slice(1).map((r,i)=>match(rows[i],r,settings));
  const centers=rows.slice(2,-2).map((row,j)=>{
    const window=rows.slice(j,j+5),links=steps.slice(j,j+4);
    const w=window.map(r=>r.wavelength_nm);
    const assess=values=>{
      const five=derivative(w,values),three=derivative(w.slice(1,4),values.slice(1,4));
      const delta=five.value-three.value;
      const amplification=Math.max(five.amplification,three.amplification);
      if (![five.value,three.value,delta,amplification].every(Number.isFinite))
        return {status:'unresolved_frequency',group_index:null};
      const status=amplification>max_amplification ? 'ill_conditioned_stencil' :
        Math.abs(delta)>max_group_delta ? 'step_sensitive' : 'estimated';
      return {status,group_index:status==='estimated'?five.value:null,delta,amplification};
    };
    const missing=links.find(t=>t.status!=='compared');
    const tracks=array(count,i=>{
      if (missing) return {order:i,status:missing.status,group_index:null};
      const orders=[null,null,i,null,null],signs=[0,0,1,0,0];
      for (const k of [1,0,2,3]) {
        const prev=k<2?k+1:k, next=k<2?k:k+1;
        const m=k<2 ? links[k].matches.find(t=>t.to===orders[prev]) : links[k].matches[orders[prev]];
        if (m.status!=='matched') return {order:i,status:m.status,group_index:null};
        orders[next]=k<2?m.from:m.to;
        signs[next]=signs[prev]*m.sign;
      }
      const indices=orders.map((u,k)=>window[k].modes[u].n_eff);
      return {order:i,orders,signs,...assess(indices)};
    });
    const stable=!missing && links.every(s=>s.principal_powers[0]>=min_overlap);
    const subspace_mean=stable ? assess(window.map(r=>r.modes.reduce((s,m)=>s+m.n_eff/count,0))) :
      {status:missing?.status ?? 'changing_subspace',group_index:null};
    return {wavelength_nm:row.wavelength_nm,tracks,subspace_mean};
  });
  return {method:'vector-mode-overlap-track',count,spacing_nm,settings,
    samples:rows.map(({vectors,...r})=>r),steps,centers};
};
