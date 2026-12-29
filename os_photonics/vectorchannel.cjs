'use strict';

const Z0=376.730313668;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const grid=(nx,ny,f)=>array(ny,j=>array(nx,i=>f(i,j)));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const norm=a=>Math.sqrt(dot(a,a));
const positive=x=>Number.isFinite(x) && x>0;

// Oriented edge unknowns: Ex on horizontal edges, Ey on vertical edges.
// PEC tangential edges are fixed to zero. Ez lives at interior vertices.
function discretize(g,h,k) {
  const ny=g.length, nx=g[0].length, eps=g.map(row=>row.map(n=>n*n));
  const edges=[],nodes=[],cells=[];
  const ex=grid(nx,ny+1,()=>-1),ey=grid(nx+1,ny,()=>-1);
  for (let j=0;j<ny;++j) {
    if (j) for (let i=0;i<nx;++i)
      ex[j][i]=edges.push({eps:(eps[j-1][i]+eps[j][i])/2,i,j,x:true})-1;
    for (let i=1;i<nx;++i)
      ey[j][i]=edges.push({eps:(eps[j][i-1]+eps[j][i])/2,i,j,x:false})-1;
  }
  const N=edges.length;
  const M=array(N,()=>new Float64Array(N));
  const peak=Math.max(...eps.flat()), kh=k*h;
  const shift=kh*kh*peak;
  if (!positive(shift)) throw new RangeError('unresolved grid scale');
  edges.forEach(({eps},i)=>{ M[i][i]=kh*kh*(peak-eps); });
  for (let j=0;j<ny;j++) for (let i=0;i<nx;i++) {
    const c=[[ey[j][i+1],1],[ey[j][i],-1],[ex[j+1][i],-1],[ex[j][i],1]]
      .filter(([v])=>v>=0);
    cells.push(c);
    for (const [u,a] of c) for (const [v,b] of c) M[u][v]+=a*b;
  }
  for (let j=1;j<ny;j++) for (let i=1;i<nx;i++) {
    const e=(eps[j][i]+eps[j][i-1]+eps[j-1][i]+eps[j-1][i-1])/4;
    const d=[[ex[j][i],1],[ex[j][i-1],-1],[ey[j][i],1],[ey[j-1][i],-1]];
    nodes.push({i,j,e,d});
    for (const [u,a] of d) for (const [v,b] of d) M[u][v]+=a*b*edges[v].eps/e;
  }
  // M = (kh)^2 (peak I - eps_t) + C^T C + D^T eps_z^-1 D eps_t.
  // Non-symmetric at interfaces. Use a band LU without assuming SPD.
  const band=2*nx+1;
  const lu=M.map(row=>row.slice());
  for (let i=0;i<N;i++) {
    if (!(Math.abs(lu[i][i])>1e-13)) throw new RangeError('unresolved edge operator pivot');
    const end=Math.min(N,i+band+1);
    for (let j=i+1;j<end;j++) if (lu[j][i]!==0) {
      const factor=lu[j][i]/=lu[i][i];
      for (let l=i+1;l<end;l++) lu[j][l]-=factor*lu[i][l];
    }
  }
  function inverse(v) {
    const x=v.slice();
    for (let i=0;i<N;i++)
      for (let j=Math.max(0,i-band);j<i;j++) x[i]-=lu[i][j]*x[j];
    for (let i=N-1;i>=0;i--) {
      for (let j=i+1;j<Math.min(i+band+1,N);j++) x[i]-=lu[i][j]*x[j];
      x[i]/=lu[i][i];
    }
    return x;
  }
  function apply(v) {
    return Float64Array.from(M,(row,i)=>{
      let s=0;
      for (let j=Math.max(0,i-band);j<Math.min(i+band+1,N);j++) s+=row[j]*v[j];
      return s;
    });
  }
  return {nx,ny,N,edges,nodes,cells,ex,ey,kh,shift,inverse,apply};
}

function reconstruct(op,v,bh,h,keep) {
  const {nx,ny,N,edges,nodes,cells,ex,ey,kh}=op;
  const ez=grid(nx+1,ny+1,()=>0);
  const rot=cells.map(c=>c.reduce((s,[u,a])=>s+a*v[u],0));
  for (const {i,j,e,d} of nodes)
    ez[j][i]=d.reduce((s,[u,a])=>s+a*edges[u].eps*v[u],0)/(bh*e);
  // W=(Z0 Hy,-Z0 Hx) collocated with (Ex,Ey); Ez and Hz are imaginary.
  const W=Float64Array.from(edges,({x,i,j},u)=>
    (bh*v[u]-(x ? ez[j][i+1]-ez[j][i] : ez[j+1][i]-ez[j][i]))/kh);
  const flux=dot(v,W)*h*h*1e-18/(2*Z0);
  if (!positive(flux)) return null;
  const at=v.reduce((p,x,i)=>Math.abs(x)>Math.abs(v[p]) ? i : p,0);
  const scale=Math.sign(v[at])/Math.sqrt(flux);
  const divE=[], longitudinal=[];
  for (const {i,j,e,d} of nodes) {
    divE.push(d.reduce((s,[u,a])=>s+a*edges[u].eps*v[u],0)-bh*e*ez[j][i]);
    longitudinal.push(d.reduce((s,[u,a])=>s+a*W[u],0)-kh*e*ez[j][i]);
  }
  const divH=cells.map((c,i)=>bh*rot[i]/kh-c.reduce((s,[u,a])=>s+a*W[u],0));
  const curlError=new Float64Array(N);
  cells.forEach((c,i)=>c.forEach(([u,a])=>{curlError[u]+=a*rot[i]/kh;}));
  let power_W=0,edge=0,total=0;
  edges.forEach(({x,i,j,eps},u)=>{
    curlError[u]+=bh*W[u]-kh*eps*v[u];
    power_W+=scale*scale*h*h*1e-18*v[u]*W[u]/(2*Z0);
    const p=eps*v[u]**2;
    total+=p;
    if (x ? i===0 || i===nx-1 || j===1 || j===ny-1 :
        j===0 || j===ny-1 || i===1 || i===nx-1) edge+=p;
  });
  const electric=norm(edges.map(({eps},u)=>eps*v[u]));
  const result={power_W,edge_transverse_fraction:edge/total,
    divergence_E:norm(divE)/electric,divergence_H:norm(divH)/norm(W),
    curl_residual:Math.hypot(norm(curlError),norm(longitudinal))/(kh*electric)};
  if (keep) {
    const samples=(ids,f)=>ids.map(row=>row.map(u=>[u<0?0:f(u)*scale,0]));
    result.fields={
      Ex_V_m:samples(ex,u=>v[u]),Ey_V_m:samples(ey,u=>v[u]),
      Ez_V_m:ez.map(row=>row.map(x=>[0,x*scale])),
      Hx_A_m:samples(ey,u=>-W[u]/Z0),Hy_A_m:samples(ex,u=>W[u]/Z0),
      Hz_A_m:grid(nx,ny,(i,j)=>[0,-rot[j*nx+i]*scale/(kh*Z0)])};
  }
  return result;
}

function solve(g,h,k,count,tol,max,keep) {
  const op=discretize(g,h,k);
  const {N,kh,shift,inverse,apply}=op;
  const diagnostics=[],modes=[],q=[],columns=[],accepted=[];
  // Sequential real Schur iteration. Undo upper triangular coupling
  // before testing the right eigenvector of the original operator.
  for (let order=0;order<count;order++) {
    let v=Float64Array.from({length:N},(_,i)=>Math.cos(1.231*(order+1)*(i+1)));
    let error=Infinity,value,field,col,iterations=0;
    while (iterations<max) {
      iterations++;
      v=inverse(v);
      for (let pass=0;pass<2;pass++) for (const u of q) {
        const c=dot(u,v);
        for (let i=0;i<N;i++) v[i]-=c*u[i];
      }
      const length=norm(v);
      if (!positive(length)) throw new RangeError('unresolved inverse iteration');
      for (let i=0;i<N;i++) v[i]/=length;
      const mv=apply(v);
      value=dot(v,mv);
      col=[...q.map(u=>dot(u,mv)),value];
      const coeff=col.map(()=>0);
      coeff[order]=1;
      field=v.slice();
      for (let j=order-1;j>=0;j--) {
        let rhs=col[j];
        for (let l=j+1;l<order;l++) rhs+=columns[l][j]*coeff[l];
        const gap=value-columns[j][j];
        coeff[j]=Math.abs(gap)>tol*kh*kh ? rhs/gap : 0;
        for (let i=0;i<N;i++) field[i]+=coeff[j]*q[j][i];
      }
      const len=norm(field);
      for (let i=0;i<N;i++) field[i]/=len;
      error=norm(apply(field).map((x,i)=>x-value*field[i]))/(kh*kh);
      if (error<=tol) break;
    }
    const b2=shift-value;
    const d={order,iterations,residual_n2:error,beta2_h2:b2};
    if (error>tol || !Number.isFinite(error)) {
      diagnostics.push({...d,status:'unconverged'});
      break;
    }
    q.push(v);
    columns.push(col);
    if (b2<=tol*kh*kh) {
      diagnostics.push({...d,status:'below_or_near_cutoff'});
      break;
    }
    if (value<=0 || accepted.some(u=>Math.abs(dot(u,field))>1-1e-7)) {
      diagnostics.push({...d,status:'rejected_spurious_or_duplicate'});
      break;
    }
    accepted.push(field);
    const bh=Math.sqrt(b2);
    const fields=reconstruct(op,field,bh,h,keep);
    if (!fields || !positive(fields.power_W) || !(Math.max(fields.curl_residual,fields.divergence_E,fields.divergence_H)<=10*tol)) {
      diagnostics.push({...d,status:'rejected_maxwell_residual'});
      break;
    }
    diagnostics.push({...d,status:'propagating_box_mode'});
    modes.push({order,n_eff:bh/kh,beta_rad_m:bh/h*1e9,...fields});
  }
  return {nx:op.nx,ny:op.ny,spacing_nm:h,modes,diagnostics};
}

module.exports=function vectorchannel(input) {
  const {index_grid:g,wavelength_nm,spacing_nm:h,count=1,padding_cells:p=1,
    tolerance_n2:tol=1e-8,max_iterations:max=300}=input;
  const nx=g?.[0]?.length, ny=g?.length;
  if (![wavelength_nm,h,tol].every(positive) || !Number.isInteger(count) || count<1 || count>4 ||
      !Number.isInteger(max) || max<1 || max>1000 || !Number.isInteger(p) || p<1 ||
      !Array.isArray(g) || !(nx>=3 && ny>=3 && nx<=12 && ny<=12 && Math.max(nx,ny)+2*p<=24) ||
      !g.every(row=>Array.isArray(row) && row.length===nx && row.every(positive)))
    throw new RangeError('need 3..12 square-pitch cells per axis, real positive indices, count 1..4 and valid scales');
  const k=2*Math.PI/wavelength_nm;
  const run=(v,d,out=false)=>solve(v,d,k,count,tol,max,out);
  const base=run(g,h,true);
  const mesh=run(g.flatMap(row=>[0,1].map(()=>row.flatMap(n=>[n,n]))),h/2);
  const clamp=(v,n)=>Math.max(0,Math.min(n-1,v-p));
  const window=run(grid(nx+2*p,ny+2*p,(i,j)=>g[clamp(j,ny)][clamp(i,nx)]),h);
  for (const mode of base.modes) {
    for (const [label,r] of Object.entries({mesh,window})) {
      const m=r.modes[mode.order];
      mode[label+'_delta_n_eff']=m ? m.n_eff-mode.n_eff : null;
    }
  }
  return {method:'vector-pec-edge-modes',wavelength_nm,tolerance_n2:tol,padding_cells:p,
    max_phase_step_rad:k*h*Math.max(...g.flat()),...base,mesh,window};
};
