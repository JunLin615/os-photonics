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

// The two staggered support families have all boundaries on half
// pitches. Their union gives a (possibly redundant) partition of the
// translation box into rectangles with bilinear projected amplitudes.
function knots(s,t,h,d,c,e) {
  const lo=c-e,hi=c+e;
  if (!Number.isFinite(lo)||!Number.isFinite(hi)||(e>0&&lo===hi)||
      Math.max(Math.abs(lo),Math.abs(hi))+s*h/2>t*d*(0.5+1e-12))
    throw new RangeError('registration box must stay within receiver');
  const out=new Set([lo,hi]);
  if (e>0) for (let i=0;i<=2*s;i++) for (let j=0;j<=2*t;j++) {
    const x=((j-t)*d-(i-s)*h)/2;
    if (x>lo&&x<hi) out.add(x);
  }
  return [...out].sort((a,b)=>a-b);
}

// Accumulate the adjoint of the area transfer on each original sample.
// A single complex sample error is shared by all its intersections.
function sourceDual(sx,sy,ex,n,h) {
  const cols=sx+Number(!ex),rows=sy+Number(ex),size=cols*rows;
  const E=new Float64Array(size*n),W=new Float64Array(size*n),Z=376.730313668;
  function add(x,y,area,de,dw) {
    const offset=(y*cols+x)*n;
    for (let i=0;i<n;i++) {
      E[offset+i]+=area*de[i];
      W[offset+i]+=area*dw[i];
    }
  }
  function finish(K) {
    for (let y=0;y<rows;y++) for (let x=0;x<cols;x++) {
      const edge=ex?(y===0||y===sy):(x===0||x===sx);
      const factor=0.25e-18/(h*h*(edge?0.5:1));
      const k=(y*cols+x)*n;
      for (let i=0;i<n;i++) for (let j=0;j<n;j++) {
        K[i][j]+=factor*(E[k+i]*E[k+j]/Z+Z*W[k+i]*W[k+j]);
      }
    }
  }
  return {add,finish};
}

function registration(input,launch,kernels,G,axes,joint) {
  const {fields:f,field_spacing_nm:h,spacing_nm:d}=input;
  const sx=f.Ex_V_m[0].length,sy=f.Ey_V_m.length,n=G.length;
  const {nx,ny,modes}=launch;
  const [X,Y]=axes,count=X.length*Y.length;
  if (count>4096||count*(sx+nx+4)*(sy+ny+4)*n>2000000)
    throw new RangeError('registration partition too large for this solver');
  const record=()=>({value:-1,center_nm:null});
  function update(r,v,x,y) {
    if (!Number.isFinite(v)) throw new RangeError('unresolved registration moment');
    if (v>r.value) {r.value=v;r.center_nm=[x,y];}
  }
  const metric=v=>G.reduce((s,row,i)=>s+row.reduce((a,g,j)=>a+g*dot(v[i],v[j]),0),0);
  function summary() {
    return {max_change_sqrt_W:array(n,record),max_measured_W:array(n,record),
      max_joint_change_sqrt_W:joint?record():null,max_joint_measured_W:joint?record():null};
  }
  const result={center_error_nm:input.coverage.center_error_nm,vertices:count,
    max_diagonal:array(n,record),max_trace:joint?record():null,forward:summary(),backward:summary()};
  const noise=input.coverage.measurement_error;
  if (noise) result.measurement_error={max_diagonal:array(n,record),max_trace:joint?record():null};
  for (const x of X) for (const y of Y) {
    const noiseK=noise?array(n,()=>array(n,()=>0)):null;
    const e=array(n,()=>[0,0]),w=array(n,()=>[0,0]),diag=array(n,()=>0);
    let trace=0;
    for (const {ek,hk,dual} of kernels) {
      const ex=ek==='Ex_V_m',sign=ex?1:-1;
      const adjoint=noise?sourceDual(sx,sy,ex,n,h):null;
      const xx=partial(sx,nx,!ex,h/d,x/d),yy=partial(sy,ny,ex,h/d,y/d);
      for (const v of yy) for (const u of xx) {
        const {de,dw,K,tr}=dual[v.j][u.j],area=u.span*v.span*d*d;
        if (v.i<0||u.i<0) {
          for (let i=0;i<n;i++) diag[i]+=area*K[i][i];
          trace+=area*tr;
        } else {
          if (adjoint) adjoint.add(u.i,v.i,area,de,dw);
          for (let i=0;i<n;i++) {
            accumulate(e[i],f[ek][v.i][u.i],area*0.25e-18*sign*dw[i]);
            accumulate(w[i],f[hk][v.i][u.i],area*0.25e-18*sign*de[i]);
          }
        }
      }
      if (adjoint) adjoint.finish(noiseK);
    }
    if (noiseK) {
      const rec=result.measurement_error;
      noiseK.forEach((r,i)=>update(rec.max_diagonal[i],r[i],x,y));
      if (joint) {
        const t=G.reduce((s,row,i)=>s+row.reduce((a,v,j)=>a+v*noiseK[i][j],0),0);
        update(rec.max_trace,Math.max(0,t),x,y);
      }
    }
    diag.forEach((a,i)=>update(result.max_diagonal[i],a,x,y));
    if (joint) update(result.max_trace,Math.max(0,trace),x,y);
    for (const key of ['forward','backward']) {
      const r=result[key],sign=key==='forward'?1:-1;
      const v=e.map((z,i)=>[z[0]+sign*w[i][0],z[1]+sign*w[i][1]]);
      const diff=v.map((z,i)=>sub(z,modes[i][key]));
      for (let i=0;i<n;i++) {
        update(r.max_change_sqrt_W[i],Math.hypot(...diff[i]),x,y);
        update(r.max_measured_W[i],dot(v[i],v[i]),x,y);
      }
      if (joint) {
        update(r.max_joint_change_sqrt_W,Math.sqrt(Math.max(0,metric(diff))),x,y);
        update(r.max_joint_measured_W,Math.max(0,metric(v)),x,y);
      }
    }
  }
  return result;
}

function bounds(input,launch,missing) {
  const {center_nm,exterior_norm_limit_W:B,source}=input.coverage;
  const {measurement_error:noise,registration_source=source,exterior_source=source}=input.coverage;
  const named=s=>typeof s==='string'&&s.trim().length>0;
  if (noise!==undefined&&(!Number.isFinite(noise?.norm_limit_W)||noise.norm_limit_W<0||!named(noise.source)))
    throw new RangeError('need a sourced nonnegative sample error norm_limit_W');
  if (B!==undefined&&(!Number.isFinite(B)||B<0||!named(exterior_source)))
    throw new RangeError('need nonnegative exterior norm limit and its source');
  const areas=missing.map(m=>m.area.flat().reduce((a,b)=>a+b,0));
  const total=launch.nx*launch.ny*launch.spacing_nm**2;
  if (!positive(total)||Math.abs(areas[0]-areas[1])>1e-10*total)
    throw new RangeError('edge area mismatch');
  const info={center_nm,exterior_norm_limit_W:B,source,missing_area_nm2:areas[0],
    measured_fraction:1-areas[0]/total};
  if (noise) info.measurement_error={source:noise.source,norm_limit_W:noise.norm_limit_W};
  if (B!==undefined) info.exterior_source=exterior_source;
  const axes=input.coverage.center_error_nm;
  let shifts;
  if (axes!==undefined) {
    info.registration_source=registration_source;
    if (!pair(axes)||axes.some(x=>x<0)||!named(registration_source))
      throw new RangeError('need sourced nonnegative center_error_nm bounds');
    const {fields:f,field_spacing_nm:h,spacing_nm:d}=input;
    shifts=[knots(f.Ex_V_m[0].length,launch.nx,h,d,center_nm[0],axes[0]),
      knots(f.Ey_V_m.length,launch.ny,h,d,center_nm[1],axes[1])];
  }
  if (launch.status!=='projected') return {...info,status:'no_resolved_modes'};
  const noLimit=B===undefined&&areas[0]>0;
  if (noLimit&&!shifts&&!noise) return {...info,status:'missing_exterior_limit'};
  const {modes}=vectorchannel(input),n=modes.length,G=launch.power_gram;
  const inv=inverse(G),Z=376.730313668;
  const K=array(n,()=>array(n,()=>0));
  const kernels=missing.map(({area,ek,hk})=>{
    const dual=area.map((row,y)=>row.map((a,x)=>{
      const e=modes.map(m=>m.fields[ek][y][x][0]);
      const w=modes.map(m=>m.fields[hk][y][x][0]);
      const de=inv.map(r=>r.reduce((s,v,j)=>s+v*e[j],0));
      const dw=inv.map((_,i)=>w.reduce((s,v,j)=>s+inv[j][i]*v,0));
      let tr=0;
      const local=array(n,i=>array(n,j=>{
        const k=0.25e-18*(de[i]*de[j]/Z+Z*dw[i]*dw[j]);
        K[i][j]+=a*k;
        tr+=G[i][j]*k;
        return k;
      }));
      return {de,dw,K:local,tr};
    }));
    return {ek,hk,dual};
  });
  // Certify the coherent power metric by strict diagonal dominance.
  const joint=G.every((row,i)=>row[i]>row.reduce((s,g,j)=>
    s+(i===j?0:Math.abs((g+G[j][i])/2)),0))&&launch.forward_W>=0&&launch.backward_W>=0;
  const sweep=(shifts||noise)?registration(input,launch,kernels,G,
    shifts??center_nm.map(c=>[c]),joint):null;
  const reg=shifts?sweep:null;
  if (noise) {
    const rec=sweep.measurement_error;
    const radius=t=>Math.sqrt(noise.norm_limit_W)*Math.sqrt(t);
    const radii=rec.max_diagonal.map(r=>radius(r.value));
    const combined=joint?radius(rec.max_trace.value):null;
    if (![...radii,combined??0].every(Number.isFinite)) throw new RangeError('unresolved measurement error');
    Object.assign(info.measurement_error,rec,{per_mode_radius_sqrt_W:radii,joint_radius_sqrt_W:combined});
    delete sweep.measurement_error;
  }
  if (reg) info.registration=reg;
  if (noLimit) return {...info,status:'missing_exterior_limit'};
  function limits(i,k) {
    const tail=Math.sqrt(B??0)*Math.sqrt(Math.max(0,k));
    const measured=!noise?0:i===null?info.measurement_error.joint_radius_sqrt_W:
      info.measurement_error.per_mode_radius_sqrt_W[i];
    let radius=0;
    const out={};
    for (const key of ['forward','backward']) {
      const p=(i===null?launch:launch.modes[i])[key+'_W'];
      const a=reg?.[key];
      const shift=!a?0:i===null?a.max_joint_change_sqrt_W.value:a.max_change_sqrt_W[i].value;
      const max=!a?p:Math.max(p,i===null?a.max_joint_measured_W.value:a.max_measured_W[i].value);
      radius=Math.max(radius,shift+tail+measured);
      out[key+'_W']=[Math.max(0,Math.sqrt(p)-shift-tail-measured)**2,(Math.sqrt(max)+tail+measured)**2];
    }
    if (![...out.forward_W,...out.backward_W,radius].every(Number.isFinite))
      throw new RangeError('unresolved window bound');
    return {...out,radius,tail};
  }
  const per_mode=launch.modes.map(({order,forward,backward},i)=>{
    const {radius,tail,...intervals}=limits(i,reg?reg.max_diagonal[i].value:K[i][i]);
    return {order,forward,backward,radius_sqrt_W:radius,exterior_radius_sqrt_W:tail,...intervals};
  });
  const trace=G.reduce((s,row,i)=>s+row.reduce((a,g,j)=>a+g*K[i][j],0),0);
  const both=joint?limits(null,reg?reg.max_trace.value:trace):null;
  return {...info,status:areas[0]?'conditional':'complete',per_mode,sensitivity_gram:K,
    joint_radius_sqrt_W:both?.radius??null,joint_exterior_radius_sqrt_W:both?.tail??null,
    forward_W:both?.forward_W??null,backward_W:both?.backward_W??null};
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
