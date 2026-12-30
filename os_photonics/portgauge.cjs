'use strict';
const pi=Math.PI,tau=2*pi;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const matrix=(n,f)=>array(n,i=>array(n,j=>f(i,j)));
const finite=Number.isFinite;
const nonnegative=x=>finite(x)&&x>=0;
const named=x=>typeof x==='string'&&x.trim().length;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(finite);
const phase=x=>[Math.cos(x),Math.sin(x)];
const wrap=x=>Math.atan2(Math.sin(x),Math.cos(x));
const rotate=([x,y],t)=>[x*Math.cos(t)-y*Math.sin(t),x*Math.sin(t)+y*Math.cos(t)];

function dataset(row,n) {
  const {channels,reference_planes_nm:planes,wavelength_nm:w,source,S}=row;
  const vector=(v,test)=>Array.isArray(v)&&v.length===n&&v.every(test);
  if (!named(source)||!finite(w)||w<=0||!vector(channels,named)||new Set(channels).size!==n||
      !vector(planes,finite)||!vector(S,r=>vector(r,pair)))
    throw new RangeError('need source, wavelength, channels, reference planes and complex S');
  const errors=row.absolute_error_bounds??matrix(n,()=>row.absolute_error??0);
  if (!vector(errors,r=>vector(r,nonnegative))||
      (row.absolute_error_bounds!=null&&row.absolute_error!==undefined))
    throw new RangeError('use either scalar absolute_error or entrywise absolute_error_bounds');
  return {source,reference_planes_nm:planes,absolute_error_bounds:errors};
}

// D[u][v] bounds y_v-y_u. Maintain all shortest paths when inserting
// one constraint. A negative cycle proves this unwrapping impossible.
function tighten(D,u,v,bound) {
  if (bound>=D[u][v]) return true;
  if (D[v][u]+bound < -1e-12) return false;
  const w=Math.max(bound,-D[v][u]);
  const left=D.map(row=>row[u]),right=D[v].slice();
  for (let i=0;i<D.length;i++) for (let j=0;j<D.length;j++)
    D[i][j]=Math.min(D[i][j],left[i]+w+right[j]);
  return true;
}

// x_i=(y_i-y_{i+n})/2. Each interval on x_i+x_j is equivalent
// to two symmetric lower and two symmetric upper difference constraints:
// any x solution lifts to y=(x,-x), and averaging recovers x from y.
function arc(D,n,i,j,lo,hi) {
  return tighten(D,i+n,j,hi)&&tighten(D,j+n,i,hi)&&
    tighten(D,i,j+n,-lo)&&tighten(D,j,i+n,-lo);
}

module.exports=function portgauge({reference:A,target:B,tolerance=1e-10,max_branches=512}) {
  const n=A?.channels?.length;
  if (!A||!B||!Number.isInteger(n)||n<1||n>16||!nonnegative(tolerance)||
      !Number.isInteger(max_branches)||max_branches<1||max_branches>4096)
    throw new RangeError('need two port datasets, 1..16 channels, nonnegative tolerance and 1..4096 branches');
  const reference=dataset(A,n),target=dataset(B,n);
  if (A.wavelength_nm!==B.wavelength_nm||A.channels.some((s,i)=>B.channels[i]!==s))
    throw new RangeError('same wavelength and channel order required');
  const out={method:'reciprocal-port-phase-consistency',channels:A.channels,
    wavelength_nm:A.wavelength_nm,reference,target,tolerance,max_branches,branches:0};
  const edges=[];
  const limits=matrix(n,(i,j)=>reference.absolute_error_bounds[i][j]+target.absolute_error_bounds[i][j]+tolerance);
  for (let i=0;i<n;i++) for (let j=0;j<n;j++) {
    const a=A.S[i][j],b=B.S[i][j],u=Math.hypot(...a),v=Math.hypot(...b);
    const e=limits[i][j]+16*Number.EPSILON*Math.max(u,v),d=Math.abs(u-v);
    if (!finite(u+v+e)) throw new RangeError('unresolved complex scale');
    if (d>e) return {...out,status:'incompatible',reason:'magnitude',entry:[i,j],gap:d-e};
    if (e>=u+v) continue; // including unobserved zeros
    const span=2*Math.asin(Math.min(1,0.5*Math.sqrt((e-d)/u)*Math.sqrt((e+d)/v)));
    const angle=wrap(Math.atan2(b[1],b[0])-Math.atan2(a[1],a[0]));
    if (!finite(span)) throw new RangeError('unresolved phase arc');
    edges.push({i,j,angle,span});
  }
  // A low-uncertainty spanning tree fixes representatives modulo 2pi.
  // Its alternating sign determines the remaining continuous freedom.
  edges.sort((a,b)=>a.span-b.span);
  const group=Array(n).fill(-1),sign=Array(n),offset=Array(n),components=[];
  const D=matrix(2*n,(i,j)=>i===j?0:Infinity);
  for (let root=0;root<n;root++) if (group[root]<0) {
    const id=components.length;
    group[root]=id;sign[root]=1;offset[root]=0;
    for (;;) {
      const e=edges.find(({i,j})=>(group[i]===id&&group[j]<0)||(group[j]===id&&group[i]<0));
      if (!e) break;
      const {i,j,angle,span}=e;
      const [p,q]=group[i]===id?[i,j]:[j,i];
      group[q]=id;sign[q]=-sign[p];offset[q]=wrap(angle-offset[p]);
      e.tree=true;
      arc(D,n,i,j,-span,span);
    }
    const odd=edges.find(({i,j})=>group[i]===id&&sign[i]===sign[j]);
    const t=odd?wrap(odd.angle-offset[odd.i]-offset[odd.j])*sign[odd.i]/2:0;
    const indices=group.flatMap((g,i)=>g===id?[i]:[]);
    for (const i of indices) offset[i]=wrap(offset[i]+sign[i]*t);
    // A common sign flip preserves all products in a component.
    arc(D,n,root,root,odd?-pi:0,odd?pi:0);
    components.push({channels:indices.map(i=>A.channels[i]),alternating_sign:indices.map(i=>sign[i]),
      freedom:odd?'common_sign':'continuous'});
  }
  out.components=components;
  out.phase_product_identifiable=matrix(n,(i,j)=>group[i]===group[j]&&
    (components[group[i]].freedom==='common_sign'||sign[i]!==sign[j]));
  function witness(theta) {
    let max_residual=0;
    const predicted_S=matrix(n,(i,j)=>rotate(A.S[i][j],theta[i]+theta[j]));
    for (let i=0;i<n;i++) for (let j=0;j<n;j++) {
      const [x,y]=predicted_S[i][j],[u,v]=B.S[i][j];
      const r=Math.hypot(x-u,y-v);
      if (!finite(r)||r>limits[i][j]+128*Number.EPSILON*Math.max(Math.hypot(u,v),Math.hypot(x,y))) return null;
      max_residual=Math.max(max_residual,r);
    }
    return {...out,status:'compatible',phase_rad:theta.map(wrap),
      factors:theta.map(phase),predicted_S,max_residual};
  }
  const first=witness(offset);
  if (first) return first;
  const cycles=edges.filter(e=>!e.tree);
  let stopped=false,roundoff=false,first_conflict=null;
  function search(M,k) {
    if (k===cycles.length) {
      const y=array(2*n,j=>Math.min(...M.map(row=>row[j])));
      const r=witness(offset.map((v,i)=>v+(y[i]-y[i+n])/2));
      if (!r) roundoff=true;
      return r;
    }
    const {i,j,angle,span}=cycles[k];
    const t=wrap(angle-offset[i]-offset[j]);
    const lo=-M[i][j+n],hi=M[i+n][j];
    const a=Math.ceil((lo-t-span-1e-12)/tau),b=Math.floor((hi-t+span+1e-12)/tau);
    if (a>b&&!first_conflict) first_conflict={entry:[i,j],center_rad:t,half_width_rad:span,
      available_sum_rad:[lo,hi],tree_offset_rad:wrap(offset[i]+offset[j])};
    for (let l=a;l<=b;l++) {
      if (out.branches>=max_branches) {stopped=true;return null;}
      out.branches++;
      const P=M.map(row=>row.slice()),c=t+l*tau;
      if (arc(P,n,i,j,c-span,c+span)) {
        const r=search(P,k+1);
        if (r||stopped) return r;
      }
    }
    return null;
  }
  const found=search(D,0);
  if (found) return found;
  if (stopped||roundoff) return {...out,status:'unresolved',reason:stopped?'branch_limit':'roundoff'};
  return {...out,status:'incompatible',reason:'phase_closure',first_conflict};
};
