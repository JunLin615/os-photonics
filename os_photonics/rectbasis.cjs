'use strict';
const aslab=require('./aslab.cjs');
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));

// One quadrant, coordinate k0 x. Cubic Hermite values and derivatives
// vanish at the last knot for zero extension. Four Gauss points
// integrate the products exactly on each material interval.
function axis(nodes,split) {
  const N=2*(nodes.length-1);
  const G=array(2,()=>array(3,()=>array(3,()=>array(N,()=>new Float64Array(N)))));
  for (let i=0;i<N/2;i++) {
    const h=nodes[i+1]-nodes[i];
    for (const [x,w] of [[0.8611363115940526,0.34785484513745385],
        [0.3399810435848563,0.6521451548625461]]) for (const sign of [-1,1]) {
      const t=(1+sign*x)/2,u=1-t;
      const F=[
        [u*u*(1+2*t),h*t*u*u,t*t*(3-2*t),-h*t*t*u],
        [-6*t*u/h,u*(1-3*t),6*t*u/h,t*(3*t-2)],
        [(12*t-6)/h**2,(6*t-4)/h,(6-12*t)/h**2,(6*t-2)/h]
      ];
      for (let j=0;j<4 && 2*i+j<N;j++) for (let l=0;l<4 && 2*i+l<N;l++)
        for (let a=0;a<3;a++) for (let b=0;b<3;b++) {
          const v=F[a][j]*F[b][l]*w*h/2;
          G[0][a][b][2*i+j][2*i+l]+=v;
          if (i<split) G[1][a][b][2*i+j][2*i+l]+=v;
        }
    }
  }
  return G;
}

function trial(p,polarization,split,outside) {
  const {n_core:n,n_clad:c,wavelength_nm,core_nm}=p;
  const nodes=core_nm.map(d=>{
    const r=Math.PI*d/wavelength_nm;
    return [...array(split+1,i=>r*i/split),...outside.map(x=>r+x/c)];
  });
  const [X,Y]=nodes.map(v=>axis(v,split));
  const M=2*(split+outside.length);
  const modes=[];
  // H=(b A,b B,i div(A,B)), b=beta/k0. For Ex, B even-even, A odd-odd.
  for (let i=0;i<M;i++) for (let j=0;j<M;j++) for (const A of [true,false]) {
    const drop=A===(polarization==='Ey')?1:0;
    if (i!==drop && j!==drop) modes.push({i,j,A});
  }
  const N=modes.length;
  const matrix=array(3,()=>array(N,()=>new Float64Array(N)));
  // H and curl terms [dx order,dy order,sign].
  const terms=modes.map(({A})=>A?
    {C:[1,0,1],X:[1,1,1],Y:[2,0,-1],Z:[0,1,-1],U:null,V:[0,0,1]}:
    {C:[0,1,1],X:[0,2,1],Y:[1,1,-1],Z:[1,0,1],U:[0,0,-1],V:null});
  for (let i=0;i<N;i++) for (let j=0;j<=i;j++) {
    const a=modes[i],b=modes[j],u=terms[i],v=terms[j];
    function product(p,q,weighted=true) {
      if (!p || !q) return 0;
      const value=t=>X[t][p[0]][q[0]][a.i][b.i]*Y[t][p[1]][q[1]][a.j][b.j];
      return p[2]*q[2]*(weighted?value(0)/(c*c)+(1/(n*n)-1/(c*c))*value(1):value(0));
    }
    matrix[0][i][j]=product(u.X,v.X)+product(u.Y,v.Y)-product(u.C,v.C,false);
    matrix[1][i][j]=product(u.X,v.U)+product(u.U,v.X)+product(u.Y,v.V)+
      product(u.V,v.Y)+product(u.Z,v.Z)-product(u.U,v.U,false)-product(u.V,v.V,false);
    matrix[2][i][j]=product(u.U,v.U)+product(u.V,v.V);
  }
  const start=matrix[0].map((row,i)=>{
    let j=0;
    while(j<i && !row[j] && !matrix[1][i][j] && !matrix[2][i][j]) j++;
    return j;
  });
  const B=array(N,()=>new Float64Array(N));
  function pivot(t) {
    for (let i=0;i<N;i++) for (let j=start[i];j<=i;j++) {
      let x=matrix[0][i][j]+t*(matrix[1][i][j]+t*matrix[2][i][j]);
      for (let l=Math.max(start[i],start[j]);l<j;l++) x-=B[i][l]*B[j][l];
      if (!Number.isFinite(x)) throw new RangeError('unresolved spline matrix');
      if (i===j && x<=0) return i;
      B[i][j]=i===j?Math.sqrt(x):x/B[j][j];
    }
    return N;
  }
  const info={size:N};
  let lo=c*c,hi=n*n;
  if (pivot(lo)===N) return {...info,status:'no_witness'};
  if (pivot(hi)!==N) throw new RangeError('invalid spline bracket');
  for (let i=0;i<36;i++) {
    const t=(lo+hi)/2;
    if (pivot(t)===N) hi=t;
    else lo=t;
  }
  // Recover the negative direction and check the original form.
  const b=Math.sqrt(hi),lower=b-(b-c)*1e-5,t=lower*lower;
  const j=pivot(t);
  if (j===N) return {...info,status:'marginal'};
  const v=new Float64Array(N);
  v[j]=1;
  for (let i=j-1;i>=0;i--) {
    for (let l=i+1;l<=j;l++) v[i]-=B[l][i]*v[l];
    v[i]/=B[i][i];
  }
  let sum=0,norm=0;
  for (let i=0;i<=j;i++) for (let l=0;l<=i;l++) {
    const a=matrix[0][i][l],d=t*matrix[1][i][l],e=t*t*matrix[2][i][l];
    const w=(i===l?1:2)*v[i]*v[l];
    sum+=w*(a+d+e);
    norm+=Math.abs(w)*(Math.abs(a)+Math.abs(d)+Math.abs(e));
  }
  if (!(sum< -1e-12*norm && lower>c)) return {...info,status:'marginal'};
  return {...info,status:'bound_witness',n_eff:b,witness_n_eff:lower,negative_margin:-sum/norm};
}

// Retain parity normal to each enclosing slab.
function upper(p,pol) {
  return Math.min(...p.core_nm.map((thickness_nm,i)=>{
    const normal=pol===(i?'Ey':'Ex');
    const solve=polarization=>aslab({wavelength_nm:p.wavelength_nm,n_core:p.n_core,
      n_top:p.n_clad,n_bottom:p.n_clad,thickness_nm,polarization}).modes;
    const te=solve('TE'),tm=solve('TM');
    return Math.max(te[normal?1:0]?.n_eff??p.n_clad,tm[normal?0:1]?.n_eff??p.n_clad);
  }));
}

// In wavelength units a fixed core expands as frequency rises. The
// magnetic form decreases, so the leading sector index cannot fall.
module.exports=function assess(input,samples,integrate) {
  const {length_nm:L,delay_fs,phase_rad,incident_sqrt_W:[[x,y],[a,b]]}=input;
  const tau=2*Math.PI;
  const points=samples.map(s=>{
    const p={...input,wavelength_nm:s.wavelength_nm};
    function check(pol) {
      const coarse=trial(p,pol,1,[1,5]),fine=trial(p,pol,2,[1,5]);
      const upper_n_eff=upper(p,pol);
      const lower_n_eff=Math.max(s[pol+'_witness'],fine.witness_n_eff??0,coarse.witness_n_eff??0);
      if (!(lower_n_eff<=upper_n_eff)) throw new RangeError('inconsistent variational and slab bounds');
      return {coarse,fine,lower_n_eff,upper_n_eff};
    }
    const Ex=check('Ex'),Ey=check('Ey');
    const scale=tau*L/s.wavelength_nm;
    return {frequency_THz:s.frequency_THz,wavelength_nm:s.wavelength_nm,Ex,Ey,
      phase_interval_rad:[scale*(Ex.lower_n_eff-Ey.upper_n_eff),scale*(Ex.upper_n_eff-Ey.lower_n_eff)]};
  });
  function predict(key) {
    if (!points.every(q=>q.Ex[key].n_eff && q.Ey[key].n_eff)) return null;
    return integrate(points.map(q=>({relative_rad:phase_rad+tau*q.frequency_THz*delay_fs*1e-3-
      tau*L*(q.Ex[key].n_eff-q.Ey[key].n_eff)/q.wavelength_nm})),input);
  }
  const mean=(x*x+y*y+a*a+b*b)/2,amp=Math.hypot(x,y)*Math.hypot(a,b);
  const angle=Math.atan2(x*b-y*a,x*a+y*b)+phase_rad;
  let low=0,high=0;
  for (let i=1;i<points.length;i++) {
    const u=points[i-1],v=points[i];
    const d0=u.Ex.lower_n_eff-v.Ey.upper_n_eff;
    const d1=v.Ex.upper_n_eff-u.Ey.lower_n_eff;
    const edges=[u,v].flatMap(q=>[d0,d1].map(d=>
      angle+tau*q.frequency_THz*delay_fs*1e-3-tau*L*d/q.wavelength_nm));
    const l=Math.min(...edges),h=Math.max(...edges);
    const contains=t=>Math.ceil((l-t)/tau)<=Math.floor((h-t)/tau);
    low+=contains(Math.PI)?-1:Math.min(Math.cos(l),Math.cos(h));
    high+=contains(0)?1:Math.max(Math.cos(l),Math.cos(h));
  }
  return {points,coarse:predict('coarse'),fine:predict('fine'),
    plus_interval_W:[mean+amp*low/(points.length-1),mean+amp*high/(points.length-1)]};
};
