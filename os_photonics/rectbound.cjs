'use strict';

const aslab=require('./aslab.cjs');
const {sector}=require('./rectvector.cjs');
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const positive=x=>Number.isFinite(x) && x>0;
const dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0);

// Integral of normalized Hermite functions on [-u,u] from their
// endpoint Wronskian. Diagonal entries follow the ladder recurrence.
function interval(u,N) {
  const phi=[Math.exp(-u*u/2)*Math.PI**(-0.25)];
  for (let j=0;j<N;j++)
    phi.push((Math.SQRT2*u*phi[j]-Math.sqrt(j)*(phi[j-1]||0))/Math.sqrt(j+1));
  const derivative=phi.map((v,j)=>Math.sqrt(2*j)*(phi[j-1]||0)-u*v);
  // Positive series for erf, scaled before summation.
  let term=2*u*phi[0]**2,sum=term;
  for (let i=1;i<=512;i++) {
    term*=2*u*u/(2*i+1);
    sum+=term;
    if (term<sum*1e-16) break;
  }
  const diag=[sum];
  for (let j=1;j<N;j++) diag.push(diag[j-1]-Math.sqrt(2/j)*phi[j]*phi[j-1]);
  return array(N,m=>array(N,n=>m===n?diag[m]:(m+n)%2?0:
    (derivative[m]*phi[n]-phi[m]*derivative[n])/(n-m)));
}

// H = (b A, b B, i C), C = dx A + dy B, with derivatives
// scaled by 1/k0. curl(H)/k0 = (i X, i Y, b Z).
function trial(p,degree,scale) {
  const {n_core:n,n_clad:c,wavelength_nm,core_nm,polarization}=p;
  const k=2*Math.PI/wavelength_nm;
  const [Ix,Iy]=scale.map((s,i)=>interval(core_nm[i]/(2*s),degree+3));
  const neg=a=>a.map(([m,n,v])=>[m,n,-v]);
  function D(a,axis) {
    const result=[];
    for (const [m,n,v] of a) {
      const j=axis?n:m,t=v/(k*scale[axis]*Math.SQRT2);
      if (j) result.push([axis?m:m-1,axis?n-1:n,t*Math.sqrt(j)]);
      result.push([axis?m:m+1,axis?n+1:n,-t*Math.sqrt(j+1)]);
    }
    return result;
  }
  function product(a,b,weight=false) {
    let sum=0;
    for (const [m,l,x] of a) for (const [i,j,y] of b) {
      const all=Number(m===i && l===j);
      sum+=x*y*(weight?all/(c*c)+(1/(n*n)-1/(c*c))*Ix[m][i]*Iy[l][j]:all);
    }
    return sum;
  }
  const basis=[];
  for (let m=0;m<=degree;m++) for (let l=m%2;l<=degree;l+=2) {
    const a=(polarization==='Ey')===(m%2===0),v=[[m,l,1]];
    const A=a?v:[],B=a?[]:v,C=D(v,a?0:1);
    basis.push({m,l,A,B,C,X:D(C,1),Y:neg(D(C,0)),Z:a?neg(D(A,1)):D(B,0)});
  }
  // Matrix of integral n^-2 |curl H/k0|^2 - |H|^2 is quadratic in b².
  const N=basis.length;
  const forms=basis.map((u,i)=>array(i+1,j=>{
    const v=basis[j];
    return [
      product(u.X,v.X,true)+product(u.Y,v.Y,true)-product(u.C,v.C),
      product(u.Z,v.Z,true)+product(u.Y,v.A,true)+product(u.A,v.Y,true)-
        product(u.X,v.B,true)-product(u.B,v.X,true)-Number(i===j),
      product(u.A,v.A,true)+product(u.B,v.B,true)
    ];
  }));
  function factor(t) {
    const L=array(N,()=>new Float64Array(N));
    for (let i=0;i<N;i++) for (let j=0;j<=i;j++) {
      const [a,b,d]=forms[i][j];
      let x=a+t*(b+t*d);
      for (let l=0;l<j;l++) x-=L[i][l]*L[j][l];
      if (i===j && !(x>0)) return null;
      L[i][j]=i===j?Math.sqrt(x):x/L[j][j];
    }
    return L;
  }
  const info={degree,scale_nm:scale,size:N};
  let lo=c*c,hi=n*n;
  if (factor(lo)) return {...info,status:'no_witness'};
  if (!factor(hi)) throw new RangeError('unresolved variational bracket');
  for (let r=0;r<39;r++) {
    const t=(lo+hi)/2;
    if (factor(t)) hi=t;
    else lo=t;
  }
  const L=factor(hi),v=array(N,i=>Math.cos(1+i));
  for (let r=0;r<3;r++) {
    for (let i=0;i<N;i++) {
      for (let j=0;j<i;j++) v[i]-=L[i][j]*v[j];
      v[i]/=L[i][i];
    }
    for (let i=N-1;i>=0;i--) {
      for (let j=i+1;j<N;j++) v[i]-=L[j][i]*v[j];
      v[i]/=L[i][i];
    }
    const length=Math.hypot(...v);
    for (let i=0;i<N;i++) v[i]/=length;
  }
  const t=hi,b=Math.sqrt(t);
  if (!(t>c*c && Number.isFinite(t))) throw new RangeError('unresolved cladding threshold');
  const residual=Math.hypot(...basis.map((_,i)=>dot(v,basis.map((_,j)=>{
    const [a,b,d]=forms[Math.max(i,j)][Math.min(i,j)];
    return a+t*(b+t*d);
  }))));
  // Test the same coefficients directly at a lower propagation
  // constant. Recompute the full volume form independently of Cholesky.
  const sum=name=>basis.flatMap((r,i)=>r[name].map(([m,l,x])=>[m,l,x*v[i]]));
  const A=sum('A'),B=sum('B'),C=sum('C'),X=sum('X'),Y=sum('Y'),Z=sum('Z');
  const times=(x,a)=>a.map(([m,l,z])=>[m,l,z*x]);
  const trial_b=b-0.001*(b-c),s=trial_b**2;
  const U=X.concat(times(-s,B)),V=Y.concat(times(s,A));
  const magnetic=s*(product(A,A)+product(B,B))+product(C,C);
  const quotient=(product(U,U,true)+product(V,V,true)+s*product(Z,Z,true))/magnetic;
  const flux=b*(product(Y.concat(times(t,A)),A,true)-product(X.concat(times(-t,B)),B,true));
  if (!(positive(flux) && residual<1e-7 && positive(quotient)))
    throw new RangeError('unresolved open trial field');
  const witness=trial_b>c && quotient<1-1e-10;
  // Energy velocity is an independent check on the frequency slope
  // for nondispersive media. Flux and energy use the same peak phasors.
  const ex=X.concat(times(-t,B)),ey=Y.concat(times(t,A));
  const electricNorm=product(ex,ex,true)+product(ey,ey,true)+t*product(Z,Z,true);
  const magneticNorm=t*(product(A,A)+product(B,B))+product(C,C);
  const energy_group_index=(electricNorm+magneticNorm)/(2*flux);
  const energy_mismatch=(electricNorm-magneticNorm)/(electricNorm+magneticNorm);
  if (!positive(energy_group_index)) throw new RangeError('unresolved energy flux');
  const peak=v.map(Math.abs).indexOf(Math.max(...v.map(Math.abs)));
  const amplitude=Math.sign(v[peak])/Math.sqrt(flux*376.730313668*scale[0]*scale[1]*1e-18/2);
  if (!Number.isFinite(amplitude)) throw new RangeError('unresolved magnetic normalization');
  return {...info,status:witness?'bound_witness':'marginal',n_eff:b,residual,
    energy_group_index,energy_mismatch,energy_J_m:energy_group_index/299792458,
    witness_n_eff:trial_b,rayleigh_ratio:quotient,
    decay_length_nm:1/(k*Math.sqrt(t-c*c)),
    H_series_A_m:basis.map(({m,l,A},i)=>({m,n:l,Hx:A.length?b*amplitude*v[i]:0,
      Hy:A.length?0:b*amplitude*v[i]}))};
}

module.exports=function rectbound(p) {
  const {wavelength_nm,n_core,n_clad,core_nm,box_nm,polarization,degree:D=8}=p;
  const pair=a=>Array.isArray(a)&&a.length===2&&a.every(positive);
  if (![wavelength_nm,n_core,n_clad].every(positive)||n_core<n_clad||!pair(core_nm)||
      !['Ex','Ey'].includes(polarization)||!Number.isInteger(D)||D<4||D>12||D%2||
      (box_nm!==undefined && (!pair(box_nm)||box_nm.some((x,i)=>x<=core_nm[i]))))
    throw new RangeError('expected positive nm dimensions, core >= clad, Ex or Ey and even degree 4..12');
  const scale=p.scale_nm===undefined?core_nm.map(x=>Math.max(0.4*x,wavelength_nm/(4*n_core))):p.scale_nm;
  if (!pair(scale)||scale.some((s,i)=>core_nm[i]/s>16))
    throw new RangeError('unresolved Hermite scales');
  const info={method:'open-hermite-magnetic',wavelength_nm,n_core,n_clad,core_nm,polarization};
  const slab=n_core===n_clad?n_core:aslab({wavelength_nm,n_core,n_bottom:n_clad,n_top:n_clad,
    polarization:'TE',thickness_nm:Math.min(...core_nm)}).modes[0]?.n_eff;
  if (!slab) throw new RangeError('unresolved slab bound');
  const strip=({H_series_A_m,...s})=>s;
  const base=strip(trial(p,D-2,scale)),fine=trial(p,D,scale);
  const shifted=strip(trial(p,D,scale.map(x=>1.35*x)));
  const delta=r=>r.n_eff && fine.n_eff?fine.n_eff-r.n_eff:null;
  let box;
  if (box_nm) {
    const q=sector({...p,spacing_nm:1,core_cells:core_nm,
      padding_cells:box_nm.map((x,i)=>(x-core_nm[i])/2)},D,polarization,0);
    box={box_nm,...strip(q),open_minus_box:delta(q),
      exceeds_slab_bound:q.n_eff===undefined?null:q.n_eff>slab+1e-8};
  }
  if (fine.n_eff>slab+1e-8) throw new RangeError('violated enclosing slab bound');
  return {...info,status:fine.status,base,fine,shifted,box,
    slab_upper_n_eff:slab,basis_delta:delta(base),scale_delta:delta(shifted)};
};

// Internal companion for fixed-scale frequency perturbations in rectphase.
module.exports.trial=trial;
