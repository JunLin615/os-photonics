'use strict';
const vectorchannel=require('./vectorchannel.cjs');
const Z0=376.730313668;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const dot=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0);
const positive=x=>Number.isFinite(x) && x>0;

// Products of RMS-normalized box harmonics, integrated only over
// the central material interval and divided by the full box width.
function integral(m,n,f,sine) {
  if (sine && (!m || !n)) return 0;
  function cosine(k) {
    return k===0 ? f : 2*Math.cos(k*Math.PI/2)*Math.sin(k*Math.PI*f/2)/(Math.PI*k);
  }
  return Math.sqrt((m?2:1)*(n?2:1))*(cosine(m-n)+(sine?-1:1)*cosine(m+n))/2;
}

// In each reflection sector, expand H as (A sin cos, B cos sin,
// i C cos cos). a A + d B = b C enforces zero divergence identically.
// b=beta/k0. X,Y,Z are curl H/k0 coefficients after removing (i,i,1).
function sector(p,limit,pol,extra) {
  const [nx,ny]=p.core_cells.map((v,i)=>v+2*(p.padding_cells[i]+extra));
  const [w,h]=[nx,ny].map(n=>n*p.spacing_nm);
  const fx=p.core_cells[0]/nx,fy=p.core_cells[1]/ny;
  const modes=[];
  for (let m=pol==='Ey'?1:0;m<=limit;m+=2)
    for (let n=pol==='Ey'?0:1;n<=limit;n+=2) {
      const a=m*p.wavelength_nm/(2*w),d=n*p.wavelength_nm/(2*h);
      const u=Math.hypot(a,d);
      modes.push({m,n,a,d,u,longitudinal:true});
      if (m && n) modes.push({m,n,a,d,u,longitudinal:false});
    }
  const N=modes.length;
  const matrices=[[false,true],[true,false],[true,true]].map(([sx,sy])=>
    modes.map(v=>Float64Array.from(modes,q=>{
      const core=integral(v.m,q.m,fx,sx)*integral(v.n,q.n,fy,sy);
      const full=Number(v.m===q.m && v.n===q.n && (!sx || v.m!==0) && (!sy || v.n!==0));
      return full/p.n_clad**2+(1/p.n_core**2-1/p.n_clad**2)*core;
    })));
  const [Ix,Iy,Iz]=matrices;
  // Lowest curl-curl eigenvalue crosses k0^2 when the shifted
  // Rayleigh matrix ceases to be positive definite.
  function factor(b) {
    const basis=modes.map(({a,d,u,longitudinal})=>{
      const t=Math.hypot(b,u);
      const [A,B,C]=longitudinal?[a/u*b/t,d/u*b/t,u/t]:[d/u,-a/u,0];
      return {A,B,C,X:-d*C-b*B,Y:b*A+a*C,Z:d*A-a*B};
    });
    const L=array(N,()=>new Float64Array(N));
    for (let i=0;i<N;i++) {
      const r=basis[i];
      for (let j=0;j<=i;j++) {
        const s=basis[j];
        let x=r.X*s.X*Ix[i][j]+r.Y*s.Y*Iy[i][j]+r.Z*s.Z*Iz[i][j]-Number(i===j);
        for (let k=0;k<j;k++) x-=L[i][k]*L[j][k];
        if (i===j && !(x>0)) return null;
        L[i][j]=i===j?Math.sqrt(x):x/L[j][j];
      }
    }
    return {basis,L};
  }
  let lo=0,hi=p.n_core;
  if (factor(lo)) return {status:'below_cutoff',size:N};
  if (!factor(hi)) throw new RangeError('unresolved index bracket');
  for (let j=0;j<40;j++) {
    const b=(lo+hi)/2;
    if (factor(b)) hi=b;
    else lo=b;
  }
  if (lo<1e-7) return {status:'near_cutoff',size:N};
  const {basis,L}=factor(hi);
  const v=array(N,i=>Math.cos(i+1));
  for (let step=0;step<3;step++) {
    for (let i=0;i<N;i++) {
      for (let j=0;j<i;j++) v[i]-=L[i][j]*v[j];
      v[i]/=L[i][i];
    }
    for (let i=N-1;i>=0;i--) {
      for (let j=i+1;j<N;j++) v[i]-=L[j][i]*v[j];
      v[i]/=L[i][i];
    }
    const norm=Math.hypot(...v);
    for (let i=0;i<N;i++) v[i]/=norm;
  }
  const apply=(I,key)=>I.map(row=>dot(row,basis.map((r,i)=>r[key]*v[i])));
  const X=apply(Ix,'X'),Y=apply(Iy,'Y'),Z=apply(Iz,'Z');
  const residual=Math.hypot(...basis.map((r,i)=>r.X*X[i]+r.Y*Y[i]+r.Z*Z[i]-v[i]));
  const flux=Z0*w*h*1e-18/2*dot(v,basis.map((r,i)=>r.A*Y[i]-r.B*X[i]));
  if (!positive(flux) || !(residual<1e-8)) throw new RangeError('unresolved variational eigenpair');
  const sign=Math.sign(v[v.map(Math.abs).indexOf(Math.max(...v.map(Math.abs)))]);
  const scale=sign/Math.sqrt(flux);
  return {status:'propagating',n_eff:hi,beta_rad_m:2*Math.PI*hi*1e9/p.wavelength_nm,
    above_cladding:hi>p.n_clad,size:N,residual,power_W:flux*scale**2,
    H_series_A_m:basis.map(({A,B,C},i)=>({m:modes[i].m,n:modes[i].n,
      A:A*v[i]*scale,B:B*v[i]*scale,C:C*v[i]*scale}))};
}

// Identify a reflection sector by both field components, including
// their vector signs. Rotated or degenerate mixtures stay unassigned.
function purity(mode,pol) {
  let norm=0,proj=0;
  for (const name of ['Ex','Ey']) {
    const g=mode.fields[name+'_V_m'],s=name===pol?1:-1;
    const x=g[0].length-1,y=g.length-1;
    for (let j=0;j<=y;j++) for (let i=0;i<=x;i++) {
      const a=g[j][i][0];
      norm+=a*a;
      proj+=((a+s*g[j][x-i][0]+s*g[y-j][i][0]+g[y-j][x-i][0])/4)**2;
    }
  }
  return proj/norm;
}

module.exports=function rectvector(p) {
  const {wavelength_nm,spacing_nm,n_core,n_clad,core_cells:c,padding_cells:d,
    harmonics:H=6}=p;
  const pair=a=>Array.isArray(a) && a.length===2 && a.every(x=>Number.isInteger(x) && x>=1);
  if (![wavelength_nm,spacing_nm,n_core,n_clad].every(positive) || n_core<n_clad ||
      !pair(c) || !pair(d) || c.some((x,i)=>x+2*d[i]>12) ||
      !Number.isInteger(H) || H<3 || H>8)
    throw new RangeError('need positive nm scales, core >= cladding, two cell pairs, box <=12 and harmonics 3..8');
  const [nx,ny]=c.map((v,i)=>v+2*d[i]);
  const index_grid=array(ny,j=>array(nx,i=>
    i>=d[0] && i<nx-d[0] && j>=d[1] && j<ny-d[1]?n_core:n_clad));
  const edge=vectorchannel({wavelength_nm,spacing_nm,index_grid,count:2,max_iterations:600});
  const summary=({H_series_A_m,...other})=>other;
  const sectors=['Ex','Ey'].map(pol=>{
    const base=sector(p,H,pol,0),fine=sector(p,2*H,pol,0),wide=sector(p,2*H,pol,1);
    const match=edge.modes.find(m=>purity(m,pol)>0.999999);
    const delta=m=>m?.n_eff && fine.n_eff ? m.n_eff-fine.n_eff:null;
    return {polarization:pol,base:summary(base),fine,wide:summary(wide),
      basis_delta_n_eff:delta(base)===null?null:-delta(base),window_delta_n_eff:delta(wide),
      edge_match:match?{order:match.order,purity:purity(match,pol),n_eff:match.n_eff,
        curl_residual:match.curl_residual,edge_minus_fine:delta(match)}:null};
  });
  return {method:'magnetic-ritz-pec',wavelength_nm,spacing_nm,n_core,n_clad,
    core_nm:c.map(x=>x*spacing_nm),box_nm:[nx*spacing_nm,ny*spacing_nm],harmonics:H,
    sectors,edge_diagnostics:edge.diagnostics};
};

// Same normalized basis for finite-order port matching.
module.exports.sector=sector;
module.exports.integral=integral;
