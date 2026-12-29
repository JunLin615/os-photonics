'use strict';
const vectorchannel=require('./vectorchannel.cjs');
const vectorlaunch=require('./vectorlaunch.cjs');
const positive=x=>Number.isFinite(x)&&x>0;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite);
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const grid=(nx,ny)=>array(ny,()=>array(nx,()=>[0,0]));
const sub=([x,y],[u,v])=>[x-u,y-v];
const accumulate=(z,x,w)=>{z[0]+=w*x[0];z[1]+=w*x[1];};
const dot=([x,y],[a,b])=>x*a+y*b;

// Intersect source and target dual cells on integer coordinates
// 0..2*s*t. Half-width boundary cells occur on the nodal axis.
function fragments(s,t,nodal) {
  const axis=(i,n,m)=>nodal?
    [Math.max(0,2*i-1)*m,Math.min(2*n,2*i+1)*m]:[2*i*m,(2*i+2)*m];
  const out=[];
  let i=0,j=0;
  while (i<s+Number(nodal)&&j<t+Number(nodal)) {
    const [a,b]=axis(i,s,t),[c,d]=axis(j,t,s);
    const length=Math.min(b,d)-Math.max(a,c);
    out.push({i,j,span:length/(2*s),fraction:length/(d-c)});
    if (b<=d) i++;
    if (d<=b) j++;
  }
  return out;
}

// Partial input footprint, in units of the target pitch. Include
// explicit zero-extension segments so areas always cover the full port.
function partial(s,t,nodal,ratio,center) {
  let lo=(t-s*ratio)/2+center,hi=lo+s*ratio;
  if (!(lo>=-1e-12*t&&hi<=t*(1+1e-12)&&hi>lo))
    throw new RangeError('source window must be contained in target');
  if (lo<0) lo=0;
  if (hi>t) hi=t;
  const cut=(i,n)=>nodal?Math.max(0,Math.min(n,i-0.5)):i;
  const A=[0];
  const start=lo>0?1:0,count=s+Number(nodal);
  if (start) A.push(lo);
  for (let i=1;i<count;i++) A.push(lo+ratio*cut(i,s));
  A.push(hi);
  if (hi<t) A.push(t);
  if (A.some((x,i)=>i&&!(x>A[i-1]))) throw new RangeError('unresolved source footprint');
  const out=[];
  let i=0,j=0;
  while (i+1<A.length&&j<t+Number(nodal)) {
    const c=cut(j,t),d=cut(j+1,t);
    const span=Math.min(A[i+1],d)-Math.max(A[i],c);
    const k=i-start;
    if (span>0) out.push({i:k<0||k>=count?-1:k,j,span,fraction:span/(d-c)});
    const end=A[i+1];
    if (end<=d) i++;
    if (d<=end) j++;
  }
  return out;
}

// Invert the same small, real, generally nonsymmetric power Gram
// matrix as vectorlaunch. Its two duals act on different field families.
function inverse(G) {
  const n=G.length;
  const A=G.map((r,i)=>r.concat(array(n,j=>Number(i===j))));
  for (let i=0;i<n;i++) {
    let p=i;
    for (let j=i+1;j<n;j++) if (Math.abs(A[j][i])>Math.abs(A[p][i])) p=j;
    [A[i],A[p]]=[A[p],A[i]];
    const a=A[i][i];
    if (!(Math.abs(a)>1e-12)) throw new RangeError('unresolved receiver duals');
    A[i]=A[i].map(x=>x/a);
    for (let j=0;j<n;j++) if (j!==i) {
      const b=A[j][i];
      A[j]=A[j].map((x,k)=>x-b*A[i][k]);
    }
  }
  return A.map(row=>row.slice(n));
}

function bounds(input,launch,missing) {
  const {center_nm,exterior_norm_limit_W:B,source}=input.coverage;
  if (B!==undefined&&(!Number.isFinite(B)||B<0||typeof source!=='string'||!source.trim()))
    throw new RangeError('need nonnegative exterior norm limit and its source');
  const areas=missing.map(m=>m.area.flat().reduce((a,b)=>a+b,0));
  const total=launch.nx*launch.ny*launch.spacing_nm**2;
  if (!positive(total)||Math.abs(areas[0]-areas[1])>1e-10*total)
    throw new RangeError('edge area mismatch');
  const info={center_nm,exterior_norm_limit_W:B,source,missing_area_nm2:areas[0],
    measured_fraction:1-areas[0]/total};
  if (launch.status!=='projected') return {...info,status:'no_resolved_modes'};
  if (B===undefined&&areas[0]>0) return {...info,status:'missing_exterior_limit'};
  const {modes}=vectorchannel(input),n=modes.length,G=launch.power_gram;
  const inv=inverse(G),Z=376.730313668;
  const K=array(n,()=>array(n,()=>0));
  for (const {area,ek,hk} of missing) area.forEach((row,y)=>row.forEach((a,x)=>{
    if (!a) return;
    const e=modes.map(m=>m.fields[ek][y][x][0]);
    const w=modes.map(m=>m.fields[hk][y][x][0]); // Hx sign cancels in K
    const de=inv.map(r=>r.reduce((s,v,j)=>s+v*e[j],0));
    const dw=inv.map((_,i)=>w.reduce((s,v,j)=>s+inv[j][i]*v,0));
    for (let i=0;i<n;i++) for (let j=0;j<n;j++)
      K[i][j]+=a*0.25e-18*(de[i]*de[j]/Z+Z*dw[i]*dw[j]);
  }));
  // K is the missing-region Gram of the coefficient functionals for
  // either direction. A single complex disk is sharp by Cauchy-Schwarz.
  const interval=(p,r)=>[Math.max(0,Math.sqrt(p)-r)**2,(Math.sqrt(p)+r)**2];
  const per_mode=launch.modes.map(({order,forward,backward,forward_W,backward_W},i)=>{
    const r=Math.sqrt(B??0)*Math.sqrt(K[i][i]);
    return {order,forward,backward,radius_sqrt_W:r,
      forward_W:interval(forward_W,r),backward_W:interval(backward_W,r)};
  });
  // Gershgorin bounds on the symmetric power metric. For a PSD
  // metric, tr(sym(G) K) bounds the squared joint operator norm.
  let positiveMetric=true,trace=0;
  for (let i=0;i<n;i++) {
    let off=0;
    for (let j=0;j<n;j++) {
      const s=(G[i][j]+G[j][i])/2;
      if (i!==j) off+=Math.abs(s);
      trace+=s*K[i][j];
    }
    if (!(G[i][i]>off)) positiveMetric=false;
  }
  const joint=positiveMetric&&trace>=0&&launch.forward_W>=0&&launch.backward_W>=0;
  const radius=joint?Math.sqrt(B??0)*Math.sqrt(trace):null;
  const forward_W=joint?interval(launch.forward_W,radius):null;
  const backward_W=joint?interval(launch.backward_W,radius):null;
  if (![...K.flat(),...per_mode.flatMap(m=>[...m.forward_W,...m.backward_W]),
      ...(forward_W??[]),...(backward_W??[])].every(Number.isFinite))
    throw new RangeError('unresolved window bound');
  return {...info,status:areas[0]?'conditional':'complete',per_mode,
    sensitivity_gram:K,joint_radius_sqrt_W:radius,forward_W,backward_W};
}

function moments() {
  const sums={net_W:0,E2_V2:0,H2_A2:0};
  function add(e,h,w) {
    sums.net_W+=dot(e,h)*w/2;
    sums.E2_V2+=dot(e,e)*w;
    sums.H2_A2+=dot(h,h)*w;
  }
  function result() {
    const flux_bound_W=Math.sqrt(sums.E2_V2)*Math.sqrt(sums.H2_A2)/2;
    if (![...Object.values(sums),flux_bound_W].every(Number.isFinite))
      throw new RangeError('unresolved transverse field norms');
    return {...sums,flux_bound_W};
  }
  return {add,result};
}

module.exports=function portmesh(input) {
  const {fields:f,field_spacing_nm:h,spacing_nm:d,index_grid:g}=input;
  const sx=f?.Ex_V_m?.[0]?.length,sy=f?.Ey_V_m?.length,nx=g?.[0]?.length,ny=g?.length;
  if (![h,d].every(positive)||!positive((d*1e-9)**2)||
      ![sx,sy,nx,ny].every(x=>Number.isInteger(x)&&x>0)||
      sx*sy>65536||nx>12||ny>12||input.focus!==undefined)
    throw new RangeError('need two pitches, transverse fields and a vectorchannel index grid');
  const windowed=input.coverage!==undefined,missing=[];
  const center=input.coverage?.center_nm;
  if (windowed&&!pair(center)) throw new RangeError('need coverage.center_nm in the target frame');
  if (!windowed&&(Math.abs(h/d*sx/nx-1)>1e-12||Math.abs(h/d*sy/ny-1)>1e-12))
    throw new RangeError('the registered physical rectangles must coincide');
  const fields={},original=moments(),mapped=moments(),lost=moments();
  for (const x of [true,false]) {
    const ek=x?'Ex_V_m':'Ey_V_m',hk=x?'Hy_A_m':'Hx_A_m';
    const rows=sy+Number(x),cols=sx+Number(!x);
    for (const a of [f[ek],f[hk]]) {
      if (!Array.isArray(a)||a.length!==rows||!a.every(row=>Array.isArray(row)&&
          row.length===cols&&row.every(pair))) throw new RangeError('invalid edge family '+ek+' / '+hk);
    }
    const E=fields[ek]=grid(nx+Number(!x),ny+Number(x));
    const H=fields[hk]=grid(nx+Number(!x),ny+Number(x));
    const X=windowed?partial(sx,nx,!x,h/d,center[0]/d):fragments(sx,nx,!x);
    const Y=windowed?partial(sy,ny,x,h/d,center[1]/d):fragments(sy,ny,x);
    const area=array(E.length,()=>array(E[0].length,()=>0));
    if (windowed) missing.push({area,ek,hk});
    for (const v of Y) for (const u of X) {
      if (v.i<0||u.i<0) {
        area[v.j][u.j]+=u.span*v.span*d*d;
        continue;
      }
      const weight=u.fraction*v.fraction;
      accumulate(E[v.j][u.j],f[ek][v.i][u.i],weight);
      accumulate(H[v.j][u.j],f[hk][v.i][u.i],weight);
    }
    // Calculate the missing joint E,H moment on the overlay itself.
    // Subtracting two nearly equal total fluxes would lose precision.
    for (const v of Y) for (const u of X) {
      const blank=u.i<0||v.i<0;
      const e=blank?[0,0]:f[ek][v.i][u.i],b=blank?[0,0]:f[hk][v.i][u.i];
      const em=E[v.j][u.j],bm=H[v.j][u.j];
      const area=u.span*v.span*(d*1e-9)**2;
      const orient=z=>x?z:[-z[0],-z[1]];
      original.add(e,orient(b),area);
      mapped.add(em,orient(bm),area);
      lost.add(sub(e,em),orient(sub(b,bm)),area);
    }
  }
  const before=original.result(),after=mapped.result(),residual=lost.result();
  const launch=vectorlaunch({...input,fields});
  const fraction=k=>before[k]?residual[k]/before[k]:null;
  const balance=before.net_W-residual.net_W-launch.input_net_W;
  const total=launch.status==='projected'?
    before.net_W-residual.net_W-launch.projected_net_W-launch.residual_net_W:null;
  if (![balance,total??0].every(Number.isFinite)) throw new RangeError('unresolved mesh balance');
  return {method:'staggered-dual-cell-projection',source:launch.source,
    wavelength_nm:launch.wavelength_nm,z_nm:launch.z_nm,spacing_nm:d,field_spacing_nm:h,
    ...(windowed?{coverage:bounds(input,launch,missing)}:{}),
    source_cells:[sx,sy],target_cells:[nx,ny],fields,before,after,residual,
    unresolved_E_fraction:fraction('E2_V2'),unresolved_H_fraction:fraction('H2_A2'),
    mesh_balance_error_W:balance,total_balance_error_W:total,launch};
};
