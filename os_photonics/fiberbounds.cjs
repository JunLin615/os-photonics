'use strict';
const fiberbeat=require('./fiberbeat.cjs');
const matrix=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0);

function cholesky(A) {
  const L=matrix(A.length,()=>0);
  for (let i=0;i<A.length;i++) for (let j=0;j<=i;j++) {
    const d=A[i][j]-dot(L[i],L[j]);
    if (i===j&&!(d>0)) return null;
    L[i][j]=i===j?Math.sqrt(d):d/L[j][j];
  }
  return L;
}
function solve(L,b) {
  const x=b.slice();
  for (let i=0;i<x.length;i++) {
    for (let k=0;k<i;k++) x[i]-=L[i][k]*x[k];
    x[i]/=L[i][i];
  }
  for (let i=x.length-1;i>=0;i--) {
    for (let k=i+1;k<x.length;k++) x[i]-=L[k][i]*x[k];
    x[i]/=L[i][i];
  }
  return x;
}

// Maximize signed cross power on real correlation matrices X with
// Xij = cap_ij y_ij. A log determinant and box barrier keep iterates
// feasible. The reported gap does not assume Newton convergence.
function maximize(n,edges,sign) {
  const c=edges.map(e=>sign*e.coeff*e.cap);
  function state(y,mu) {
    if (!y.every(x=>Math.abs(x)<1)) return null;
    const X=matrix(n,(i,j)=>i===j?1:0);
    edges.forEach(({i,j,cap},l)=>{X[i][j]=X[j][i]=cap*y[l];});
    const L=cholesky(X);
    if (!L) return null;
    const logdet=L.reduce((s,row,i)=>s+2*Math.log(row[i]),0);
    const barrier=y.reduce((s,x)=>s+Math.log1p(-x*x),logdet);
    return {X,L,objective:dot(c,y)+mu*barrier};
  }
  let y=c.map(()=>0),best=null;
  for (let stage=1;stage<=9;stage++) {
    const mu=10**(-stage);
    for (let iter=0;iter<36;iter++) {
      const {X,L,objective}=state(y,mu);
      // W = mu R^T R stays positive semidefinite even if the
      // triangular inverse R is approximate. Use its actual trace
      // against X in the bound instead of assuming exact inversion.
      const R=matrix(n,(i,j)=>i===j?1:0);
      for (let i=0;i<n;i++) for (let k=0;k<n;k++) {
        for (let j=0;j<i;j++) R[i][k]-=L[i][j]*R[j][k];
        R[i][k]/=L[i][i];
      }
      const B=matrix(n,(i,j)=>R.reduce((s,row)=>s+row[i]*row[j],0));
      const trace=mu*B.reduce((s,row,i)=>s+dot(row,X[i]),0);
      const adjusted=edges.map(({i,j,cap},k)=>c[k]+2*mu*cap*B[i][j]);
      // For any feasible Y, tr(mu inv(X) Y)>=0. Maximize the
      // remaining linear form over the box independently.
      const gap=Math.min(c.reduce((s,v)=>s+Math.abs(v),0)-dot(c,y),
        trace+adjusted.reduce((s,v,k)=>s+Math.abs(v)-v*y[k],0));
      if (!best||gap<best.gap) best={X,L,gap:Math.max(0,gap),value:sign*dot(c,y)};
      if (gap<1e-10) return best;
      const grad=adjusted.map((v,k)=>v-2*mu*y[k]/(1-y[k]*y[k]));
      const H=edges.map(({i,j,cap},k)=>edges.map(({i:p,j:q,cap:d},l)=>
        2*mu*cap*d*(B[i][p]*B[j][q]+B[i][q]*B[j][p])+
        (k===l?mu*((1-y[k])**-2+(1+y[k])**-2):0)));
      const factor=cholesky(H);
      if (!factor) break;
      const step=solve(factor,grad),gain=dot(grad,step);
      if (!(gain>1e-16)) break;
      let moved=false;
      for (let t=1;t>=2**-40;t/=2) {
        const trial=y.map((v,k)=>v+t*step[k]);
        const next=state(trial,mu);
        if (next&&next.objective>=objective+0.1*t*gain) {
          y=trial;moved=true;break;
        }
      }
      if (!moved) break;
    }
  }
  return best;
}

module.exports=function fiberbounds(input) {
  const {wavelength_nm,radius_nm,n_core,n_clad,sector,panels,source,length_nm,
    half_range_nm=0,mode_power_W:p,coherence_caps:caps=[]}=input;
  if (!p||typeof p!=='object'||Array.isArray(p)||!Object.keys(p).length||
      Object.values(p).some(x=>!Number.isFinite(x)||x<=0)||!Array.isArray(caps)||
      input.forward!==undefined||input.port!==undefined||input.backward!==undefined)
    throw new RangeError('need positive named modal powers and optional coherence caps');
  const forward=Object.fromEntries(Object.entries(p).map(([k,v])=>[k,[Math.sqrt(v),0]]));
  const b=fiberbeat({wavelength_nm,radius_nm,n_core,n_clad,sector,panels,source,forward,
    lengths_nm:[length_nm],half_range_nm});
  const names=b.mode_names.filter(x=>Object.hasOwn(p,x)),n=names.length,P=b.forward_W;
  const indices=names.map(x=>b.mode_names.indexOf(x)),amp=names.map(x=>Math.sqrt(p[x]));
  const bounds=new Map();
  for (const item of caps) {
    if (!Array.isArray(item?.modes)||item.modes.length!==2||!Number.isFinite(item.max_abs)||
        item.max_abs<0||item.max_abs>1) throw new RangeError('need two names and max_abs in [0,1]');
    const [i,j]=item.modes.map(x=>names.indexOf(x)).sort((a,b)=>a-b),key=i*n+j;
    if (i<0||i===j||bounds.has(key)) throw new RangeError('unknown, self or duplicate pair');
    bounds.set(key,item.max_abs);
  }
  const base=indices.reduce((s,k,i)=>s+b.gram[k][k]*p[names[i]],0);
  const edges=[];
  for (let i=0;i<n;i++) for (let j=i+1;j<n;j++) {
    const cap=bounds.get(i*n+j)??1;
    if (!cap) continue;
    const u=indices[i],v=indices[j];
    const pair=b.pairs.find(x=>x.modes[0]===names[i]&&x.modes[1]===names[j]);
    const coeff=(b.gram[u][v]+b.gram[v][u])*pair.mean_factor*(amp[i]/Math.sqrt(P))*(amp[j]/Math.sqrt(P));
    edges.push({i,j,cap,coeff});
  }
  function extreme(sign) {
    const {X,L,gap,value}=maximize(n,edges,sign);
    // Equal-probability coherent realizations at z=0. Undo the
    // deterministic propagation from the mean receiver position.
    const ensemble=names.map((_,k)=>Object.fromEntries(names.map((name,i)=>{
      const a=Math.sqrt(n)*amp[i]*L[i][k],t=b.beta_rad_per_nm[indices[i]]*length_nm;
      return [name,[a*Math.cos(t),-a*Math.sin(t)]];
    })));
    return {feasible_W:base+P*value,gap_W:gap*P,receiver_correlation:X,launch_ensemble:ensemble};
  }
  const minimum=extreme(-1),maximum=extreme(1);
  const independent=P*edges.reduce((s,e)=>s+Math.abs(e.coeff)*e.cap,0);
  const interval_W=[minimum.feasible_W-minimum.gap_W,maximum.feasible_W+maximum.gap_W];
  const radial_change_bound_W=b.max_gram_delta*amp.reduce((a,v)=>a+v,0)**2;
  if (![...interval_W,radial_change_bound_W,base,independent].every(Number.isFinite))
    throw new RangeError('nonfinite receiver power');
  return {method:'fiber-sector-coherence-bounds',source,wavelength_nm,radius_nm,n_core,n_clad,
    sector,length_nm,half_range_nm,panels:b.panels,mode_names:names,mode_power_W:p,
    coherence_caps:caps,forward_W:P,incoherent_W:base,independent_pair_interval_W:[base-independent,base+independent],
    interval_W,minimum,maximum,radial_change_bound_W,higher_status:b.higher_status};
};
