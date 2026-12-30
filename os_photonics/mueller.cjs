"use strict";

const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const zeros=n=>Array(n).fill(0);
const vector=a=>Array.isArray(a)&&a.length===4&&a.every(Number.isFinite);
const named=s=>typeof s==="string"&&s.trim();
const positive=x=>Number.isFinite(x)&&x>0;
const square=x=>array(4,i=>x.slice(i*4,i*4+4));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);

function tailNorm(column,start) {
  let v=0;
  for (let i=start;i<column.length;i++) v=Math.hypot(v,column[i]);
  return v;
}

// Column-pivoted Householder QR of the whitened design, stored
// by columns. The triangular factor and permutation are sufficient.
function leastSquares(cols,b,tol) {
  const n=cols.length, order=array(n,i=>i), pivots=[];
  for (let k=0;k<Math.min(n,b.length);k++) {
    let pivot=k, size=0;
    for (let j=k;j<n;j++) {
      const x=tailNorm(cols[j],k);
      if (x>size) { size=x; pivot=j; }
    }
    if (size<=(pivots[0]??size)*tol) break;
    pivots.push(size);
    [cols[pivot],cols[k]]=[cols[k],cols[pivot]];
    [order[pivot],order[k]]=[order[k],order[pivot]];
    const v=cols[k].slice(k);
    v[0]+=v[0]<0?-size:size;
    const length=tailNorm(v,0);
    for (let j=0;j<v.length;j++) v[j]/=length;
    const reflect=x=>{
      let s=0;
      for (let j=0;j<v.length;j++) s+=v[j]*x[k+j];
      for (let j=0;j<v.length;j++) x[k+j]-=2*s*v[j];
    };
    for (let j=k;j<n;j++) reflect(cols[j]);
    reflect(b);
  }
  const diagnostics={rank:pivots.length,pivot_order:order,pivots};
  if (pivots.length<n)
    return {...diagnostics,status:'rank_deficient',coefficients:null,condition_inf_R:null};

  function solve(rhs) {
    const x=zeros(n);
    for (let i=n-1;i>=0;i--) {
      let s=rhs[i];
      for (let j=i+1;j<n;j++) s-=cols[j][i]*x[j];
      x[i]=s/cols[i][i];
    }
    return x;
  }
  const x=solve(b), coefficients=zeros(n), sigma=zeros(n);
  const inverse=array(n,()=>zeros(n));
  const rowSums=zeros(n), inverseSums=zeros(n);
  for (let i=0;i<n;i++) {
    coefficients[order[i]]=x[i];
    for (let j=i;j<n;j++) rowSums[i]+=Math.abs(cols[j][i]);
    const column=solve(array(n,j=>Number(i===j)));
    for (let j=0;j<n;j++) {
      inverse[order[j]][i]=column[j];
      inverseSums[j]+=Math.abs(column[j]);
      sigma[order[j]]=Math.hypot(sigma[order[j]],column[j]);
    }
  }
  const condition_inf_R=Math.max(...rowSums)*Math.max(...inverseSums);
  if (![...coefficients,...sigma,condition_inf_R].every(Number.isFinite)) throw Error('unresolved fit');
  return {...diagnostics,status:'full_rank',coefficients,sigma,condition_inf_R,inverse};
}

// Hermitian H represented by [[Re H,-Im H],[Im H,Re H]].
// The real symmetric eigenproblem has two copies of each eigenvalue.
function eigenvalues(h,V) {
  for (let sweep=0;sweep<64;sweep++) {
    let done=true;
    for (let p=0;p<7;p++) for (let q=p+1;q<8;q++) {
      const a=h[p][p], b=h[q][q], x=h[p][q];
      if (Math.abs(x)<=Number.EPSILON) continue;
      done=false;
      const theta=0.5*Math.atan2(2*x,b-a);
      const c=Math.cos(theta), s=Math.sin(theta);
      for (let k=0;k<8;k++) if (k!==p&&k!==q) {
        const u=h[p][k], v=h[q][k];
        h[p][k]=h[k][p]=c*u-s*v;
        h[q][k]=h[k][q]=s*u+c*v;
      }
      if(V)for(const row of V){
        const a=row[p], b=row[q]
        row[p]=c*a-s*b; row[q]=s*a+c*b
      }
      h[p][p]=c*c*a+s*s*b-2*c*s*x;
      h[q][q]=s*s*a+c*c*b+2*c*s*x;
      h[p][q]=h[q][p]=0;
    }
    if (done) {
      const d=h.map((r,i)=>r[i]).sort((a,b)=>b-a);
      return array(4,k=>(d[2*k]+d[2*k+1])/2);
    }
  }
  throw Error("coherency eigensolver did not converge");
}

function coherency(m) {
  // I,Q,U,V flattened in row-major order. Only V is imaginary.
  const basis=[[1,0,0,1],[1,0,0,-1],[0,1,1,0],[0,1,-1,0]];
  const scale=Math.max(...m.flat().map(Math.abs))||1;
  const h=array(8,()=>zeros(8));
  for (let i=0;i<4;i++) for (let j=0;j<4;j++) {
    // (B_j transpose) tensor B_i. V transpose changes the sign of i.
    const phase=(i===3?1:0)-(j===3?1:0);
    for (let a=0;a<4;a++) for (let b=0;b<4;b++) {
      const x=m[i][j]/scale*basis[j][a]*basis[i][b]/4;
      const r=2*(a>>1)+(b>>1), c=2*(a%2)+b%2;
      if (phase===0) { h[r][c]+=x; h[r+4][c+4]+=x; }
      else { h[r+4][c]+=phase*x; h[r][c+4]-=phase*x; }
    }
  }
  return {h,scale}
}
function diagnose(m,tol) {
  const {h,scale}=coherency(m)
  const coherency_eigenvalues=eigenvalues(h).map(v=>v*scale);
  const contrast=Math.hypot(...m[0].slice(1));
  const min_gain=m[0][0]-contrast, max_gain=m[0][0]+contrast;
  const completely_positive=coherency_eigenvalues[3]>=-tol;
  const passive=min_gain>=-tol&&max_gain<=1+tol;
  const depolarization_index=m[0][0]>0 ?
    Math.hypot(...m.flat().slice(1))/Math.sqrt(3)/m[0][0] : null;
  return {coherency_eigenvalues,completely_positive,min_gain,max_gain,passive,
    depolarization_index,physical_tol:tol,status:completely_positive&&passive ?
      "physical" : "nonphysical"};
}

// Separate the entire ellipsoid from physical Mueller matrices when
// possible. A projected, gain-limited matrix is an upper witness only.
function physicalBudget(x,B,fit_chi2,observations,radius,steps) {
  const positive=module.exports.project(x);
  const gain=positive[0]+Math.hypot(...positive.slice(1,4));
  const trial=positive.map(v=>v/Math.max(1,gain));
  let matrix=square(trial);
  let upper=0;
  for(const {split,response,incident_W,power_W,sigma_W} of observations){
    if(split!=="fit")continue;
    const value=dot(response,matrix.map(row=>dot(row,incident_W)));
    upper=Math.hypot(upper,(power_W-value)/sigma_W);
  }
  let lower=Math.sqrt(fit_chi2),reason="fit_residual";
  function bound(c,limit,label){
    const width=Math.hypot(...array(16,j=>dot(c,B.map(row=>row[j]))));
    const deficit=dot(c,x)-limit;
    if(width>0&&deficit>0){
      const needed=Math.hypot(Math.sqrt(fit_chi2),deficit/width);
      if(needed>lower){lower=needed;reason=label}
    }
  }
  const direct=zeros(16);
  direct[0]=1;
  bound(direct,1,"mean_gain");
  const contrast=Math.hypot(...x.slice(1,4));
  if(contrast>0){
    for(let j=1;j<4;j++)direct[j]=x[j]/contrast;
    bound(direct,1,"polarized_gain");
  }
  const c=x.map((v,i)=>v-positive[i]);
  // c·z = 4 trace(H(c) H(z)), with H(z) positive, trace <= 1.
  const top=diagnose(square(c),0).coherency_eigenvalues[0];
  bound(c,4*Math.max(0,top)+1e-12*(1+Math.hypot(...x)),"coherency");
  // Maximize c·x - t - |B^T c|²/2 with c the sum of a negative
  // coherency normal and a first-row Lorentz-cone normal (t,u).
  // Trial steps are never used as certificates without rechecking.
  let iterations=0;
  if(steps){
    const scale=1/(2*B.reduce((s,row)=>s+dot(row,row),0));
    function estimate(c){
      const u=array(16,j=>dot(c,B.map(row=>row[j])));
      return x.map((v,i)=>v-dot(B[i],u));
    }
    let p=zeros(16),q=zeros(16),y=p,z=q;
    for(let k=1;k<=steps&&upper-lower>1e-8*Math.max(1,upper);k++){
      const g=estimate(y.map((v,i)=>v+z[i]));
      const raw=y.map((v,i)=>v+scale*g[i]);
      const positivePart=module.exports.project(raw);
      const a=raw.map((v,i)=>v-positivePart[i]);
      const b=zeros(16);
      for(let i=0;i<4;i++)b[i]=z[i]+scale*(g[i]-Number(i===0));
      const norm=Math.hypot(...b.slice(1,4));
      if(norm>b[0]){
        b[0]=Math.max(0,(norm+b[0])/2);
        for(let i=1;i<4;i++)b[i]*=norm?b[0]/norm:0;
      }
      const momentum=(k-1)/(k+2);
      y=a.map((v,i)=>v+momentum*(v-p[i]));
      z=b.map((v,i)=>v+momentum*(v-q[i]));
      p=a;q=b;iterations=k;
      if(k%8&&k!==steps)continue;
      const normal=p.map((v,i)=>v+q[i]);
      const leak=4*Math.max(0,diagnose(square(p),0).coherency_eigenvalues[0]);
      const cost=Math.max(q[0],Math.hypot(...q.slice(1,4)));
      bound(normal,leak+cost+1e-12*(1+Math.hypot(...normal)),"joint_support");
      const estimateP=module.exports.project(estimate(normal));
      const m=Math.max(1,estimateP[0]+Math.hypot(...estimateP.slice(1,4)));
      const candidate=square(estimateP.map(v=>v/m));
      let error=0;
      for(const {split,response,incident_W,power_W,sigma_W} of observations){
        if(split!=="fit")continue;
        const pred=dot(response,candidate.map(row=>dot(row,incident_W)));
        error=Math.hypot(error,(pred-power_W)/sigma_W);
      }
      if(error<upper&&diagnose(candidate,1e-11).status==="physical"){
        matrix=candidate;upper=error;
      }
    }
  }
  const pad=1e-10*Math.max(1,upper,lower);
  if(!Number.isFinite(pad)||lower>upper+pad||diagnose(matrix,1e-11).status!=="physical")
    return {status:"unresolved"};
  const status=lower>radius+pad?"excluded":upper<=radius?"witness":"unresolved";
  return {status,reason,iterations,minimum:[Math.max(0,lower-pad),upper+pad],trial:matrix,trial_radius:upper};
}

// Distance of all held-out readings to the same fit ellipsoid.
// Search for a witness with ridge regression. A residual direction
// supplies an independent lower bound even for deficient holdout rank.
function challenge(observations,x,B,free) {
  const rows=observations.filter(r=>r.split==="holdout").map(r=>{
    const a=r.response.flatMap(v=>r.incident_W.map(w=>v*w/r.sigma_W));
    return {u:array(16,j=>dot(a,B.map(row=>row[j]))),
            b:r.power_W/r.sigma_W-dot(a,x)};
  });
  const transpose=v=>array(16,i=>rows.reduce((s,row,k)=>s+row.u[i]*v[k],0));
  const norm=v=>Math.sqrt(dot(v,v));
  const g=transpose(rows.map(r=>r.b));
  const H=array(16,i=>transpose(rows.map(r=>r.u[i])));
  let lower=0,upper=Infinity,witness;
  function test(v) {
    const scale=norm(v)>free?free/norm(v):1;
    const u=v.map(t=>t*scale);
    const residual=rows.map(r=>r.b-dot(r.u,u));
    const d=norm(residual);
    if(d<upper){upper=d;witness=u}
    if(d>0)lower=Math.max(lower,(dot(residual,rows.map(r=>r.b))-free*norm(transpose(residual)))/d);
    return norm(v);
  }
  test(zeros(16));
  if(free>0&&upper>0) {
    let lo=0,hi=norm(g)/free;
    for(let k=0;k<64&&upper-lower>1e-10*Math.max(1,upper);k++){
      const lambda=(lo+hi)/2;
      const L=array(16,()=>zeros(16));
      let ok=true;
      for(let i=0;i<16&&ok;i++)for(let j=0;j<=i;j++){
        const v=H[i][j]-dot(L[i],L[j]);
        if(i===j){
          if(!(v+lambda>0)){ok=false;break}
          L[i][j]=Math.sqrt(v+lambda);
        }else L[i][j]=v/L[j][j];
      }
      if(!ok)break;
      const z=zeros(16),u=zeros(16);
      for(let i=0;i<16;i++)z[i]=(g[i]-dot(L[i],z))/L[i][i];
      for(let j=15;j>=0;j--)u[j]=(z[j]-dot(L.map(r=>r[j]),u))/L[j][j];
      if(test(u)>free)lo=lambda;else hi=lambda;
    }
  }
  const pad=1e-10*Math.max(1,upper);
  if(!witness||!Number.isFinite(upper+lower)||lower>upper+pad)
    return {status:"unresolved"};
  return {status:"bracketed",minimum:[Math.max(0,lower-pad),upper+pad],
    witness:square(x.map((a,i)=>a+dot(B[i],witness))),used_radius:norm(witness)};
}

// Hard whitened L2 budget for fit readings, without imposing passivity.
function normalized(x,B,chi2,radius) {
  const minimum=Math.sqrt(chi2);
  const meta={fit_radius:radius,minimum};
  if(minimum>radius+1e-10*Math.max(1,minimum))return {...meta,status:"incompatible"};
  if(minimum>radius)return {...meta,status:"unresolved"};
  const free=Math.sqrt((radius-minimum)*(radius+minimum));
  const a=x[0],width=free*Math.hypot(...B[0]);
  const gain=[a-width,a+width];
  if(!(gain[0]>Math.max(0,a*1e-10)))return {...meta,gain,status:"unresolved"};
  const g=B[0].map(v=>free*v/a);
  const k=1-dot(g,g);
  const deviations=[];
  const intervals=x.map((b,i)=>{
    const m=b/a;
    const h=B[i].map((v,j)=>free*(v-m*B[0][j])/a);
    // A level m+t is reachable iff |t| <= norm(h-t*g).
    const center=-dot(h,g)/k;
    const half=Math.hypot(center,Math.hypot(...h)/Math.sqrt(k));
    deviations.push(Math.abs(center)+half);
    return [m+center-half,m+center+half];
  });
  const matrix_error=Math.hypot(...deviations);
  if(!Number.isFinite(matrix_error))throw Error("unresolved normalization");
  return {...meta,status:"bounded",gain,matrix:square(x.map(v=>v/a)),
    intervals:square(intervals),matrix_error};
}

module.exports=function mueller({source,instrument,specimen,kind,observations,fit_radius,physical_steps=0,
                                  rank_rtol=1e-12,physical_tol=1e-12}) {
  if (![source,instrument,specimen].every(named)||!["synthetic","measured"].includes(kind))
    throw Error("source, instrument, specimen and kind required");
  if (!Array.isArray(observations)||!positive(rank_rtol)||rank_rtol>=1||
      !Number.isFinite(physical_tol)||physical_tol<0)
    throw Error("provide observations and valid tolerances");
  if(fit_radius!==undefined&&(!Number.isFinite(fit_radius)||fit_radius<0||fit_radius>1e100))
    throw Error("expected nonnegative fit radius");
  if(!Number.isInteger(physical_steps)||physical_steps<0||physical_steps>512||
     (physical_steps&&fit_radius===undefined))throw Error("specify fit radius and 0 to 512 physical steps");
  const ids=new Set(), cols=array(16,()=>[]), b=[];
  for (const {id,split,response:a,incident_W:s,power_W,sigma_W} of observations) {
    if (!named(id)||ids.has(id.trim())||!["fit","holdout"].includes(split)||
        !Number.isFinite(power_W)||!positive(sigma_W)) throw Error("invalid observation");
    ids.add(id.trim());
    if (!vector(s)||!positive(s[0])||Math.hypot(...s.slice(1))>s[0]*(1+1e-14))
      throw Error("invalid incident Stokes vector");
    if (!vector(a)||!positive(a[0])||Math.hypot(...a.slice(1))>a[0]*(1+1e-14)||
        a[0]+Math.hypot(...a.slice(1))>1+1e-14) throw Error("invalid analyzer");
    if (split==="fit") {
      b.push(power_W/sigma_W);
      for (let i=0;i<4;i++) for (let j=0;j<4;j++)
        cols[4*i+j].push(a[i]*s[j]/sigma_W);
    }
  }
  if (!b.length||!b.every(Number.isFinite)||!cols.every(c=>c.every(Number.isFinite)))
    throw Error("missing fit rows or unresolved weights");
  const {coefficients,sigma,status,inverse,...qr}=leastSquares(cols,b,rank_rtol);
  const diagnostics={...qr,rank_rtol,fit_count:b.length,holdout_count:observations.length-b.length};
  if (!coefficients) return {...diagnostics,status,matrix:null,sigma_matrix:null,
    fit_chi2:null,holdout_chi2:null,residuals:null};
  const matrix=square(coefficients), sigma_matrix=square(sigma);
  let fit_chi2=0, holdout_chi2=0;
  const residuals=observations.map(({id,split,response,incident_W,power_W,sigma_W})=>{
    const predicted_W=dot(response,matrix.map(r=>dot(r,incident_W)));
    const residual_W=predicted_W-power_W, z=residual_W/sigma_W;
    if (split==="fit") fit_chi2+=z*z;
    else holdout_chi2+=z*z;
    return {id,split,predicted_W,residual_W,z};
  });
  const physics=diagnose(matrix,physical_tol);
  if (![fit_chi2,holdout_chi2,...physics.coherency_eigenvalues,physics.min_gain,
        physics.max_gain,physics.depolarization_index??0].every(Number.isFinite))
    throw Error("unresolved reconstruction");
  if(fit_radius!==undefined)
    diagnostics.normalized=normalized(coefficients,inverse,fit_chi2,fit_radius);
  if(fit_radius!==undefined)
    diagnostics.physical_budget=physicalBudget(coefficients,inverse,fit_chi2,observations,fit_radius,physical_steps);
  if(fit_radius!==undefined&&diagnostics.holdout_count&&fit_radius>=Math.sqrt(fit_chi2))
    diagnostics.holdout_test=challenge(observations,coefficients,inverse,
      Math.sqrt(Math.max(0,fit_radius**2-fit_chi2)));
  return {...diagnostics,...physics,matrix,sigma_matrix,residuals,fit_chi2,
    fit_dof:b.length-16,holdout_chi2:diagnostics.holdout_count?holdout_chi2:null};
};

module.exports.diagnose=diagnose
module.exports.project=function project(x){
  const {h,scale}=coherency(square(x))
  const V=array(8,i=>array(8,j=>Number(i===j)))
  eigenvalues(h,V)
  const p=array(8,i=>array(8,j=>V[i].reduce((s,v,k)=>
    s+v*Math.max(0,h[k][k])*V[j][k],0)*scale))
  // The real embedding doubles the Hilbert-Schmidt inner product.
  const values=p.flat()
  return projectors.map(B=>2*dot(B,values))
}
const projectors=array(16,i=>coherency(square(array(16,j=>Number(i===j)))).h.flat())
