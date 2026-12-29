'use strict';
const {sector,integral}=require('./rectvector.cjs');
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const matrix=(n,f)=>array(n,i=>array(n,j=>f(i,j)));
const add=([x,y],[a,b])=>[x+a,y+b];
const sub=([x,y],[a,b])=>[x-a,y-b];
const mul=([x,y],[a,b])=>[x*a-y*b,x*b+y*a];
const mag=z=>Math.hypot(...z);
const abs=A=>Math.max(...A.map(row=>row.reduce((s,z)=>s+mag(z),0)));
const plus=(A,B)=>matrix(A.length,(i,j)=>add(A[i][j],B[i][j]));
const scale=(A,z)=>matrix(A.length,(i,j)=>mul(A[i][j],z));
const prod=(A,B)=>matrix(A.length,(i,j)=>{
  let x=0,y=0;
  for (let k=0;k<A.length;k++) {
    const a=A[i][k],b=B[k][j];
    x+=a[0]*b[0]-a[1]*b[1];
    y+=a[0]*b[1]+a[1]*b[0];
  }
  return [x,y];
});
const apply=(A,v)=>A.map(row=>row.reduce((s,z,i)=>add(s,mul(z,v[i])),[0,0]));
const dot=(a,b)=>a.reduce((s,[x,y],i)=>add(s,mul([x,-y],b[i])),[0,0]);
const power=(Z,v)=>dot(v,apply(Z,v))[0];
const unit=n=>matrix(n,(i,j)=>[Number(i===j),0]);
function inverse(A) {
  const n=A.length,I=unit(n),M=A.map((row,i)=>row.concat(I[i]));
  const threshold=1e-13*abs(A);
  for (let j=0;j<n;j++) {
    let p=j;
    for (let i=j+1;i<n;i++) if (mag(M[i][j])>mag(M[p][j])) p=i;
    [M[p],M[j]]=[M[j],M[p]];
    const [a,b]=M[j][j],d=a*a+b*b;
    if (!(Math.sqrt(d)>threshold)) throw new RangeError('singular or near-cutoff transverse system');
    for (let k=j;k<2*n;k++) M[j][k]=mul(M[j][k],[a/d,-b/d]);
    for (let i=0;i<n;i++) if (i!==j) {
      const z=M[i][j];
      for (let k=j;k<2*n;k++) M[i][k]=sub(M[i][k],mul(z,M[j][k]));
    }
  }
  return M.map(row=>row.slice(n));
}

// Denman-Beavers iteration on -i QP. Rotating back selects +real
// propagation and +imaginary decay for exp(i beta z).
function outgoing(P,Q) {
  const A=prod(Q,P),I=unit(A.length),s=abs(A);
  let Y=scale(A,[0,-1/s]),V=I;
  for (let j=0;j<32;j++) {
    const W=inverse(Y),X=inverse(V);
    Y=scale(plus(Y,X),[0.5,0]);
    V=scale(plus(V,W),[0.5,0]);
    const error=abs(plus(prod(Y,V),scale(I,[-1,0])));
    if (error<1e-11) {
      const c=1/Math.sqrt(2*s),Z=scale(prod(P,V),[c,-c]);
      const riccati=abs(plus(prod(prod(Z,Q),Z),scale(P,[-1,0])))/abs(P);
      const symmetry=abs(matrix(A.length,(i,k)=>sub(Z[i][k],Z[k][i])))/abs(Z);
      if (!(Math.max(riccati,symmetry)<1e-8)) break;
      return {Z,riccati,symmetry,iterations:j+1};
    }
  }
  throw new RangeError('unresolved outgoing matrix branch');
}

function lead({box_nm:[w,h],wavelength_nm,polarization},spec,limit) {
  const {core_nm:[x,y],n_core,n_clad}=spec;
  const mode=sector({spacing_nm:1,core_cells:[x,y],padding_cells:[(w-x)/2,(h-y)/2],
    wavelength_nm,n_core,n_clad},limit,polarization,0);
  if (mode.status!=='propagating') throw new RangeError('selected port below or near cutoff');
  const terms=[];
  for (let m=polarization==='Ey'?1:0;m<=limit;m+=2)
    for (let n=polarization==='Ey'?0:1;n<=limit;n+=2) {
      const a=m*wavelength_nm/(2*w),d=n*wavelength_nm/(2*h);
      const rows=mode.H_series_A_m.filter(t=>t.m===m && t.n===n);
      if (m) terms.push({m,n,axis:0,g:a,r:d,H:rows.reduce((s,t)=>s+t.A,0)});
      if (n) terms.push({m,n,axis:1,g:d,r:-a,H:rows.reduce((s,t)=>s+t.B,0)});
    }
  const N=terms.length;
  function overlap(u,v,sx,sy) {
    return Number(u.m===v.m && u.n===v.n && (!sx || u.m!==0) && (!sy || u.n!==0))/n_clad**2+
      (1/n_core**2-1/n_clad**2)*integral(u.m,v.m,x/w,sx)*integral(u.n,v.n,y/h,sy);
  }
  // b U=P H and b H=Q U for U=(-Ey,Ex)/Z0.
  const P=matrix(N,(i,j)=>{
    const u=terms[i],v=terms[j];
    return [Number(i===j)-u.r*v.r*overlap(u,v,true,true),0];
  });
  const Q=inverse(matrix(N,(i,j)=>{
    const u=terms[i],v=terms[j];
    return [u.axis===v.axis?overlap(u,v,u.axis===0,u.axis===1):0,0];
  }));
  terms.forEach((u,i)=>terms.forEach((v,j)=>{
    if (u.m===v.m && u.n===v.n) Q[i][j][0]-=u.g*v.g;
  }));
  const {Z,...diag}=outgoing(P,Q);
  const f=terms.map(t=>[t.H*Math.sqrt(376.730313668*w*h*1e-18/2),0]);
  const sign=Math.sign(f[0][0]);
  if (Math.abs(f[0][0])<1e-7) throw new RangeError('ambiguous port phase');
  for (const z of f) z[0]*=sign;
  const U=apply(Z,f),ref=apply(P,f);
  const launch_error=Math.max(...U.map((z,i)=>mag(sub(mul(z,[mode.n_eff,0]),ref[i]))));
  const power_W=power(Z,f);
  if (!(Math.max(launch_error,Math.abs(power_W-1))<1e-7))
    throw new RangeError('inconsistent incident mode and outgoing operator');
  return {Z,f,P,info:{...diag,rectvector_sign:sign,launch_error,power_W,n_eff:mode.n_eff,above_cladding:mode.above_cladding}};
}

function match(input,limit) {
  const L=lead(input,input.left,limit),R=lead(input,input.right,limit);
  const sum=plus(L.Z,R.Z),inv=inverse(sum);
  function drive(a,b) {
    // Solve for common tangential H in coordinates directed into b.
    // Backward wave uses unchanged E and reversed transverse H.
    const source=apply(a.Z,a.f);
    const t=apply(inv,source.map(([x,y])=>[2*x,2*y]));
    const r=a.f.map((z,i)=>sub(z,t[i]));
    const e=apply(a.Z,r.map((z,i)=>add(z,a.f[i])));
    const u=apply(b.Z,t);
    const continuity=Math.max(...u.map((z,i)=>mag(sub(z,e[i]))));
    const reflection=dot(a.f,apply(a.Z,r)),transmission=dot(b.f,u);
    const reflected_W=power(a.Z,r),transmitted_W=power(b.Z,t);
    const selected_R=mag(reflection)**2,selected_T=mag(transmission)**2;
    const other_R=reflected_W-selected_R,other_T=transmitted_W-selected_T;
    const balance_error=1-reflected_W-transmitted_W;
    if (!(Math.max(continuity,Math.abs(balance_error),-other_R,-other_T)<1e-7))
      throw new RangeError('unresolved port or interface power');
    return {reflection,transmission,selected_R,selected_T,other_R,other_T,
      reflected_W,transmitted_W,balance_error,continuity};
  }
  const a=drive(L,R),b=drive(R,L);
  const reciprocity_error=mag(sub(a.transmission,b.transmission));
  if (!(reciprocity_error<1e-7)) throw new RangeError('non-reciprocal port projection');
  const A=a.selected_R+a.selected_T,B=b.selected_R+b.selected_T;
  const cross=dot([a.reflection,a.transmission],[b.transmission,b.reflection]);
  const max_power_gain=(A+B+Math.hypot(A-B,2*mag(cross)))/2;
  if (!(max_power_gain<1+1e-7)) throw new RangeError('active port submatrix');
  return {max_power_gain,limit,size:sum.length,left:L.info,right:R.info,condition_inf:abs(sum)*abs(inv),
    from_left:a,from_right:b,reciprocity_error,
    S:[[a.reflection,b.transmission],[a.transmission,b.reflection]]};
}

module.exports=function rectfacet(input) {
  const {wavelength_nm,box_nm,polarization,harmonics:H=3,left,right}=input;
  const positive=x=>Number.isFinite(x) && x>0;
  const pair=a=>Array.isArray(a) && a.length===2 && a.every(positive);
  if (!positive(wavelength_nm) || !pair(box_nm) || !['Ex','Ey'].includes(polarization) ||
      !Number.isInteger(H) || H<2 || H>5 || ![left,right].every(q=>
        pair(q?.core_nm) && q.core_nm.every((x,i)=>x<box_nm[i]) &&
        positive(q.n_core) && positive(q.n_clad) && q.n_core>=q.n_clad))
    throw new RangeError('need Ex or Ey, nm dimensions, lossless centered cores inside box, harmonics 2..5');
  const base=match(input,H),fine=match(input,2*H);
  const change={S_error:matrix(2,(i,j)=>mag(sub(fine.S[i][j],base.S[i][j]))),
    selected_T_delta:fine.from_left.selected_T-base.from_left.selected_T,
    total_T_delta:fine.from_left.transmitted_W-base.from_left.transmitted_W};
  return {method:'rectangular-vector-PEC-facet',wavelength_nm,box_nm,left,right,polarization,
    reference_planes_nm:[0,0],base,fine,change};
};

// Companion for rectopen. Local Ey is even-even. The TE/TM aperture
// patterns are an orthogonal rotation from the lead's U=(-Ey,Ex)/Z0.
// Use equal physical power scaling for U and H, sqrt(Z0 area/2).
function apertureLead(w,h,spec,L,terms) {
  const lead0=lead({box_nm:[w,h],wavelength_nm:1,polarization:'Ey'},spec,L);
  const {Z,f,info}=lead0,N=f.length;
  const T=matrix(N,(i,j)=>{
    const a=terms[i],b=terms[j];
    if (a.m!==b.m || a.n!==b.n) return [0,0];
    return [a.type==='TE'?-b.Y:b.X,0];
  });
  const transpose=matrix(N,(i,j)=>T[j][i]);
  const Y=prod(prod(transpose,inverse(Z)),T);
  const incident=apply(transpose,apply(Z,f));
  // Choose a real positive leading transverse electric coefficient.
  if (Math.abs(incident[0][0])<1e-7) throw new RangeError('ambiguous hybrid aperture phase');
  const sign=Math.sign(incident[0][0]);
  const e=incident.map(z=>[sign*z[0],0]);
  const drive=apply(transpose,f).map(z=>[sign*z[0],0]);
  const {rectvector_sign,...diag}=info;
  const D=prod(prod(transpose,lead0.P),prod(inverse(Z),T));
  return {Y,e,drive,D,info:{...diag,rectfacet_sign:spec.swap?-sign:sign}};
}

module.exports.aperture=function aperture(w,h,spec,L,terms,load,capture) {
  const section=apertureLead(w,h,spec,L,terms);
  const {Y,e,drive,info}=section;
  const A=plus(Y,load),inv=inverse(A);
  const field=apply(inv,drive).map(([a,b])=>[2*a,2*b]);
  const residual=Math.max(...apply(A,field).map((v,i)=>mag(sub(v,[2*drive[i][0],0]))));
  const reflected=field.map((v,i)=>sub(v,e[i]));
  const R=power(Y,reflected),r=dot(drive,reflected);
  const other_R=R-mag(r)**2;
  if (!(other_R>=-1e-7 && residual<1e-8))
    throw new RangeError('unresolved hybrid power or residual');
  if (capture) capture((port,length,source)=>
    feedback(section,apertureLead(w,h,port,L,terms),load,inv,length,source));
  return {field,R,r,residual,other_R,prescribed_W:power(load,e),
    lead:{...info,condition_inf:abs(A)*abs(inv)}};
};

// exp(i D k0 L). D has positive real or positive imaginary eigenvalues.
// Scaling and squaring propagates only outgoing waves, including decay.
function propagate(D,phase) {
  const norm=abs(D)*phase;
  if (!(norm<1e5)) throw new RangeError('unresolved section length');
  const steps=Math.max(0,Math.ceil(Math.log2(2*norm)));
  const A=scale(D,[0,phase/2**steps]);
  let E=unit(D.length),term=E;
  for (let j=1;j<=16;j++) {
    term=scale(prod(A,term),[1/j,0]);
    E=plus(E,term);
  }
  for (let j=0;j<steps;j++) E=prod(E,E);
  return E;
}

function feedback(section,port,load,inv,length,source) {
  const {Y,e,drive,D}=section;
  const N=e.length,I=unit(N);
  const diff=(A,B)=>plus(A,scale(B,[-1,0]));
  const twice=v=>v.map(([x,y])=>[2*x,2*y]);
  const joint=inverse(plus(Y,port.Y));
  const apertureR=prod(inv,diff(Y,load)),jointR=prod(joint,diff(Y,port.Y));
  const E=propagate(D,2*Math.PI*length);
  const angle=2*Math.PI*length*section.info.n_eff;
  const phase=[Math.cos(angle),Math.sin(angle)];
  const rankOne=matrix(N,(i,j)=>mul(phase,mul(e[i],drive[j])));
  const phase_error=Math.max(...apply(E,e).map((v,i)=>mag(sub(v,mul(phase,e[i])))));
  if (!(phase_error<1e-7)) throw new RangeError('unresolved propagation phase');

  // Direct response to the incident exterior wave. A and B map
  // from the aperture to the instrument and back, respectively.
  const initial=apply(inv,twice(source));
  function receive(P,loop) {
    const A=prod(jointR,P),B=prod(apertureR,P);
    const lhs=diff(I,prod(B,A));
    const gain=loop?inverse(lhs):I;
    const wave=apply(gain,initial);
    const out=apply(plus(I,jointR),apply(P,wave));
    const amplitude_sqrt_W=dot(port.drive,out);
    return {amplitude_sqrt_W,guided_W:mag(amplitude_sqrt_W)**2,
      inverse_gain_inf:abs(gain)};
  }
  const full=receive(E,true),single=receive(rankOne,true),direct=receive(E,false);
  // Launch one watt from the instrument, close the loop at the joint
  // and evaluate the resulting aperture trace for a separate contraction.
  const returnMap=prod(E,prod(apertureR,E));
  const lhs=diff(I,prod(jointR,returnMap));
  const forward=apply(inverse(lhs),apply(joint,twice(port.drive)));
  const reflected=apply(plus(I,returnMap),forward).map((z,i)=>sub(z,port.e[i]));
  const trace=apply(plus(I,apertureR),apply(E,forward));
  const R=power(port.Y,reflected),r=dot(port.drive,reflected);
  const radiated_W=power(load,trace),balance_error_W=1-R-radiated_W;
  if (!(Math.abs(balance_error_W)<1e-7 && R>=mag(r)**2-1e-7))
    throw new RangeError('unresolved instrument return');
  return {full,single,direct,single_direct:receive(rankOne,false),trace,r,R,radiated_W,balance_error_W,phase_error,
    higher_return_W:R-mag(r)**2,port:port.info};
}
