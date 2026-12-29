'use strict';

const fdfdmode=require('./fdfdmode.cjs');
const modalport=require('./modalport.cjs');
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const positive=x=>Number.isFinite(x) && x>0;
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],s)=>[a*s,b*s];
const power=([a,b])=>a*a+b*b;
const zero=[0,0];
const harmonic=(a,b)=>2*a*b/(a+b);
const apply=(M,x)=>M.map(row=>row.reduce((v,z,j)=>add(v,mul(z,x[j])),zero));

// Full eigensystem of the transverse real symmetric matrix, including
// below-light-line box channels and exponentially decaying solutions.
function jacobi(matrix) {
  const n=matrix.length, A=matrix.map(r=>r.slice());
  const V=array(n,i=>array(n,j=>Number(i===j)));
  const threshold=16*Number.EPSILON*Math.max(1,...A.flat().map(Math.abs));
  for (let sweep=0;sweep<80;sweep++) {
    let changed=false;
    for (let i=0;i<n;++i) for (let j=i+1;j<n;++j) {
      const b=A[i][j];
      if (Math.abs(b)<=threshold) continue;
      changed=true;
      const tau=(A[j][j]-A[i][i])/(2*b);
      const t=(tau<0?-1:1)/(Math.abs(tau)+Math.hypot(1,tau));
      const c=1/Math.hypot(1,t), s=t*c;
      A[i][i]-=t*b;
      A[j][j]+=t*b;
      A[i][j]=A[j][i]=0;
      for (let k=0;k<n;++k) {
        if (k!==i && k!==j) {
          const x=A[k][i], y=A[k][j];
          A[i][k]=A[k][i]=c*x-s*y;
          A[j][k]=A[k][j]=s*x+c*y;
        }
        const u=V[k][i], v=V[k][j];
        V[k][i]=c*u-s*v;
        V[k][j]=s*u+c*v;
      }
    }
    if (!changed) return V.map((_,i)=>({v:V.map(row=>row[i]),value:A[i][i]})).sort((a,b)=>b.value-a.value);
  }
  throw new RangeError('unresolved lead spectrum');
}

function termination(section) {
  const {q,H}=section;
  const n=q.length;
  const modes=jacobi(H.map((row,i)=>row.map((x,j)=>x/Math.sqrt(q[i]*q[j]))));
  const D=array(n,()=>array(n,()=>zero));
  let propagating=0, nearest_threshold=Infinity;
  for (const mode of modes) {
    const {v,value}=mode;
    // gamma + 1/gamma = 2 - (beta*d)^2. Choose outward current
    // or the smaller real root, including negative grid-scale roots.
    const c=1-value/2;
    nearest_threshold=Math.min(nearest_threshold,Math.abs(value),Math.abs(4-value));
    if (!(nearest_threshold>1e-10)) throw new RangeError('lead at a discrete channel threshold');
    const wave=Math.abs(c)<1;
    const gamma=wave ? [c,Math.sqrt(1-c*c)] :
      [1/(c+Math.sign(c)*Math.sqrt(c*c-1)),0];
    mode.gamma=gamma;
    if (wave) ++propagating;
    for (let i=0;i<n;++i) for (let j=0;j<n;++j)
      D[i][j]=add(D[i][j],scale(gamma,v[i]*v[j]*Math.sqrt(q[j]/q[i])));
  }
  return {D,modes,propagating,evanescent:n-propagating,nearest_threshold};
}

// Solve a block row against the following diagonal and source together.
function reduce(A,B) {
  const n=A.length;
  const M=A.map((r,i)=>r.concat(B[i]));
  const size=Math.max(...A.flat().map(power));
  for (let k=0;k<n;++k) {
    let pivot=k;
    for (let i=k+1;i<n;++i) if (power(M[i][k])>power(M[pivot][k])) pivot=i;
    [M[k],M[pivot]]=[M[pivot],M[k]];
    const [x,y]=M[k][k], d=x*x+y*y;
    if (!(d>size*(64*n*Number.EPSILON)**2)) throw new RangeError('unresolved longitudinal block');
    const inv=[x/d,-y/d];
    for (let j=k+1;j<M[k].length;++j) M[k][j]=mul(M[k][j],inv);
    for (let i=0;i<n;++i) if (i!==k) {
      const f=M[i][k];
      for (let j=k+1;j<M[i].length;++j) M[i][j]=sub(M[i][j],mul(f,M[k][j]));
    }
  }
  return M.map(row=>row.slice(n));
}

module.exports=input=>solve(input,false);
module.exports.box=input=>solve(input,true);
// Internal hook for a passive finite segment. Leads stay real.
module.exports.loaded=(input,material)=>solve(input,true,material);
function solve(input,box,material) {
  const {wavelength_nm,polarization,spacing_nm:h,dz_nm:d,index_grid:g,
    side='left',order=0,count=order+1}=input;
  const nx=g?.[0]?.length, nz=g?.length;
  if (![wavelength_nm,h,d].every(positive) || !['TE','TM'].includes(polarization) ||
      !['left','right'].includes(side) || !Number.isInteger(order) || order<0 ||
      !Number.isInteger(count) || count<=order || count>Math.min(nx,32) ||
      !Array.isArray(g) || !(nx>=3 && nx<=40 && nz>=2 && nz<=128) ||
      !g.every(row=>Array.isArray(row) && row.length===nx && row.every(positive)))
    throw new RangeError('need finite guide rows, polarization, side, order and matching scales');
  const te=polarization==='TE', k=2*Math.PI/wavelength_nm;
  if (!(k*d*Math.max(...g.flat())<2)) throw new RangeError('refine longitudinal sampling');
  const sections=g.map(row=>{
    const q=row.map(n=>te ? 1 : 1/(n*n));
    const H=array(nx,i=>{
      const a=(d/h)**2*(i ? harmonic(q[i-1],q[i]) : 2*q[i]);
      const b=(d/h)**2*(i+1<nx ? harmonic(q[i],q[i+1]) : 2*q[i]);
      return array(nx,j=>j===i ? (k*d*row[i])**2*q[i]-a-b :
        j===i-1 ? a : j===i+1 ? b : 0);
    });
    return {q,H};
  });
  const spec=i=>({wavelength_nm,polarization,spacing_nm:h,index_profile:g[i],count});
  const leads=new Map([[0,termination(sections[0])],[nz-1,termination(sections.at(-1))]]);
  const launch=side==='left' ? 0 : nz-1;
  const drives=[], evanescent=[];
  if (box) {
    const flux=h*1e-9*(te ? 1/376.730313668 : 376.730313668)/(2*k*d);
    for (const [l,lead] of leads) {
      const q=sections[l].q;
      const threshold=(k*d*Math.max(g[l][0],g[l].at(-1)))**2;
      lead.modes.forEach(({v,value,gamma},index)=>{
        const side=l===0?'left':'right';
        if (index>=lead.propagating) {
          evanescent.push({side,index,value,decay_per_step:Math.abs(gamma[0])});
          return;
        }
        const phase_step_rad=Math.atan2(gamma[1],gamma[0]);
        const f=v.map((x,i)=>x/Math.sqrt(q[i]));
        const peak=f.reduce((j,x,i)=>Math.abs(x)>Math.abs(f[j]) ? i : j,0);
        const scale=Math.sign(f[peak])/Math.sqrt(flux*gamma[1]);
        const primary=f.map(x=>x*scale);
        const projection=v.map((x,i)=>x*Math.sqrt(q[i])/scale);
        const injection=primary.map(x=>[0,-2*gamma[1]*x]);
        const kind=Math.abs(value-threshold)<1e-8*(k*d)**2 ? 'near_light_line' :
          value>threshold ? 'guided' : 'box_radiation';
        const basis={side,index,kind,value,phase_step_rad,discrete_beta_rad_m:phase_step_rad/d*1e9,
          primary,reference_z_nm:l*d};
        drives.push({launch:l,injection,projection,basis});
      });
    }
    if (!drives.length || drives.length>32) throw new RangeError('need 1..32 propagating box channels');
  } else {
    const mode=fdfdmode(spec(launch)).modes.find(m=>m.order===order);
    if (!mode) throw new RangeError('unresolved incident bound mode');
    const u=mode.beta_rad_m*d*0.5e-9, ratio=Math.sqrt(1-u*u);
    const injection=mode.fields[te?'E_V_m':'H_A_m'].map(([a])=>[0,-4*u*ratio*a/Math.sqrt(ratio)]);
    drives.push({launch,injection});
  }
  const link=array(nz-1,l=>sections[l].q.map((q,i)=>harmonic(q,sections[l+1].q[i])));
  const loaded=material?.({k,h,d,te});
  const blocks=[];
  for (let l=0;l<nz;++l) {
    const {q,H}=sections[l];
    const prev=loaded?.links[l-1] ?? (link[l-1] ?? q).map(x=>[x,0]);
    const next=loaded?.links[l] ?? (link[l] ?? q).map(x=>[x,0]);
    const lead=leads.get(l);
    const A=H.map((row,i)=>row.map((a,j)=>{
      let z=loaded ? loaded.matrix[l][i][j] : [a,0];
      if (i===j) z=sub(z,add(prev[i],next[i]));
      if (lead) z=add(z,scale(lead.D[i][j],q[i]));
      if (l) z=sub(z,mul(blocks[l-1][i][j],prev[i]));
      return z;
    }));
    const B=array(nx,i=>{
      const rhs=drives.map(({launch,injection},j)=>{
        let b=l===launch ? scale(injection[i],-q[i]) : zero;
        if (l) b=sub(b,mul(blocks[l-1][i][nx+j],prev[i]));
        return b;
      });
      return [...array(nx,j=>j===i ? next[i] : zero),...rhs];
    });
    blocks.push(reduce(A,B));
  }
  function recover(j) {
    const field=Array(nz);
    for (let l=nz-1;l>=0;--l) {
      const v=blocks[l].map(row=>row[nx+j]);
      field[l]=l===nz-1 ? v : apply(blocks[l].map(row=>row.slice(0,nx)),field[l+1]).map((x,i)=>sub(v[i],x));
    }
    return field;
  }
  if (box) {
    const columns=drives.map((drive,j)=>{
      const field=recover(j);
      return drives.map(({launch,projection},i)=>{
        const total=field[launch].reduce((s,z,k)=>add(s,scale(z,projection[k])),zero);
        return sub(total,[Number(i===j),0]);
      });
    });
    const j=drives.findIndex(v=>v.launch===launch && v.basis.index===order);
    if (loaded && j<0) throw new RangeError('incident box channel must propagate');
    return {basis:drives.map(d=>d.basis),evanescent,columns,
      ...(loaded ? {field:recover(j),incident_index:j} : {}),
      nearest_threshold:Math.min(...Array.from(leads.values(),lead=>lead.nearest_threshold))};
  }
  const field=recover(0), injection=drives[0].injection;
  const ghosts=new Map();
  function port(i) {
    const {D,modes,...spectrum}=leads.get(i);
    const exterior=apply(D,field[i]).map((v,j)=>i===launch ? add(v,injection[j]) : v);
    ghosts.set(i,exterior);
    const planes=i===0 ? [exterior,field[i]] : [field[i],exterior];
    const result=modalport({...spec(i),planes,z_nm:i===0 ? -d : i*d,dz_nm:d,reference_z_nm:i*d});
    return {spectrum,...result};
  }
  const left=port(0),right=port(nz-1);
  // Re-evaluate the conservative difference equation before elimination.
  let max_error=0,max_scale=0;
  for (let l=0;l<nz;++l) {
    const {q,H}=sections[l];
    const prev=field[l-1] ?? ghosts.get(l), next=field[l+1] ?? ghosts.get(l);
    for (let i=0;i<nx;++i) {
      const v=field[l][i];
      const a=scale(sub(prev[i],v),link[l-1]?.[i] ?? q[i]);
      const b=scale(sub(next[i],v),link[l]?.[i] ?? q[i]);
      let err=add(a,b), size=Math.hypot(...a)+Math.hypot(...b);
      for (let j=0;j<nx;++j) if (H[i][j]) {
        const term=scale(field[l][j],H[i][j]);
        err=add(err,term);
        size+=Math.hypot(...term);
      }
      max_error=Math.max(max_error,Math.hypot(...err));
      max_scale=Math.max(max_scale,size);
    }
  }
  const relative_residual=max_error/max_scale;
  if (!Number.isFinite(relative_residual)) throw new RangeError('unresolved equation residual');
  const [a,b]=side==='left' ? [left,right] : [right,left];
  const guided_R=side==='left' ? a.backward_W_m : a.forward_W_m;
  const guided_T=side==='left' ? b.forward_W_m : b.backward_W_m;
  const R=1-(side==='left' ? a.net_W_m : -a.net_W_m);
  const T=side==='left' ? b.net_W_m : -b.net_W_m;
  return {method:'finite-volume-full-lead-scattering',wavelength_nm,polarization,spacing_nm:h,dz_nm:d,
    side,order,reference_planes_nm:[0,(nz-1)*d],input_W_m:1,R,T,guided_R,guided_T,
    balance_error:1-R-T,relative_residual,left,right,field};
};
