'use strict';

const Z0=376.730313668;
const positive=v=>Number.isFinite(v) && v>0;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);

// Symmetric finite-volume operator shifted by the peak index squared.
// q=1 for Ey and q=1/epsilon_r for Hy. Diagonal mass q is removed
// with sqrt(q), so the eigenvectors are orthogonal in the power metric.
function solve(index,h,k,te,count,tolerance,fields) {
  const n=index.length, peak=Math.max(...index), kh2=(k*h)**2;
  const clad=Math.max(index[0],index[n-1]);
  const q=index.map(v=>te ? 1 : 1/(v*v));
  const face=array(n-1,i=>2*q[i]*q[i+1]/(q[i]+q[i+1]));
  const off=face.map((v,i)=>-v/Math.sqrt(q[i]*q[i+1]));
  const diag=index.map((v,i)=>kh2*(peak-v)*(peak+v)+
    ((i ? face[i-1] : 2*q[i])+(i<n-1 ? face[i] : 2*q[i]))/q[i]);
  const upper=Math.max(...diag)+2;
  if (!positive(upper) || !positive(kh2) || !positive(peak*peak) || !off.every(Number.isFinite)) throw new RangeError('unresolved operator scale');
  function apply(x) {
    return x.map((v,i)=>diag[i]*v+(i ? off[i-1]*x[i-1] : 0)+(i+1<n ? off[i]*x[i+1] : 0));
  }

  // Sturm inertia via shifted LDLᵀ. Protect exact zero pivots consistently.
  const piv=new Float64Array(n);
  function factor(shift) {
    let negative=0;
    for (let i=0;i<n;++i) {
      let d=diag[i]-shift-(i ? off[i-1]**2/piv[i-1] : 0);
      if (Math.abs(d)<1e-100) d=-1e-100;
      piv[i]=d;
      if (d<0) ++negative;
    }
    return negative;
  }
  const threshold=kh2*(peak-clad)*(peak+clad);
  const box_count=factor(threshold);
  const modes=[], diagnostics=[], basis=[];
  for (let order=0;order<count;++order) {
    let lo=0,hi=upper;
    for (let step=0;step<70;step++) {
      const mid=(lo+hi)/2;
      if (factor(mid)>order) hi=mid;
      else lo=mid;
    }
    const root=(lo+hi)/2;
    const gap=(threshold-root)/kh2;
    if (gap < -tolerance) {
      diagnostics.push({order,status:'below_cladding',margin_n2:gap});
      continue;
    }
    // Slightly displace inverse iteration away from the eigenvalue.
    factor(root-32*Number.EPSILON*upper);
    let v=array(n,i=>Math.cos((i+1)*(order+1)*1.23456));
    for (let step=0;step<5;step++) {
      for (let i=1;i<n;i++) v[i]-=off[i-1]*v[i-1]/piv[i-1];
      for (let i=n-1;i>=0;i--) v[i]=(v[i]-(i<n-1 ? off[i]*v[i+1] : 0))/piv[i];
      for (let pass=0;pass<2;pass++) for (const u of basis) {
        const c=dot(u,v);
        for (let i=0;i<n;++i) v[i]-=c*u[i];
      }
      const norm=Math.sqrt(dot(v,v));
      if (!positive(norm)) throw new RangeError('unresolved eigenvector');
      v=v.map(x=>x/norm);
    }
    basis.push(v);
    const err=apply(v).map((x,i)=>x-root*v[i]);
    const residual_n2=Math.sqrt(dot(err,err))/kh2;
    const status=residual_n2>tolerance ? 'unconverged' :
      gap<=Math.max(residual_n2,tolerance) ? 'unresolved_cutoff' : 'bound_candidate';
    diagnostics.push({order,status,margin_n2:gap,residual_n2});
    if (status!=='bound_candidate') continue;

    const n_eff=Math.sqrt(clad*clad+gap);
    const mode={order,n_eff,beta_rad_m:k*n_eff*1e9,residual_n2,
      edge_fraction:v[0]**2+v[n-1]**2};
    if (fields) {
      const primary=v.map((x,i)=>x/Math.sqrt(q[i]));
      const at=primary.reduce((j,x,i)=>Math.abs(x)>Math.abs(primary[j]) ? i : j,0);
      const scale=Math.sign(primary[at])*Math.sqrt(2/(h*1e-9*n_eff*(te ? 1/Z0 : Z0)));
      const f=primary.map(x=>x*scale);
      const E_V_m=f.map((x,i)=>[te ? x : x*Z0*n_eff*q[i],0]);
      const H_A_m=f.map(x=>[te ? -x*n_eff/Z0 : x,0]);
      const axial=face.map((a,i)=>[0,(te ? -1/Z0 : Z0)*a*(f[i+1]-f[i])/(h*k)]);
      mode.fields={E_V_m,H_A_m,[te ? 'Hz_A_m' : 'Ez_V_m']:axial};
      mode.power_W_m=E_V_m.reduce((s,[x],i)=>s+x*H_A_m[i][0],0)*(te ? -1 : 1)*h*0.5e-9;
      if (!positive(mode.power_W_m) || !axial.every(z=>Number.isFinite(z[1])))
        throw new RangeError('unresolved flux normalization');
    }
    modes.push(mode);
  }
  return {cells:n,spacing_nm:h,box_count,diagnostics,modes};
}

module.exports=function fdfdmode(input) {
  const {wavelength_nm,polarization,spacing_nm:h,index_profile:g,count=1,
    padding_cells:p=Math.ceil((g?.length ?? 0)/4),tolerance_n2=1e-8}=input;
  if (![wavelength_nm,h,tolerance_n2].every(positive) || !['TE','TM'].includes(polarization) ||
      !Array.isArray(g) || g.length<3 || g.length>4096 || !g.every(positive) ||
      !Number.isInteger(count) || count<1 || count>Math.min(32,g.length) ||
      !Number.isInteger(p) || p<1 || p>2048)
    throw new RangeError('need real positive cell indices, TE or TM, positive scales, valid count and padding');
  const k=2*Math.PI/wavelength_nm;
  const run=(v,d,output=false)=>solve(v,d,k,polarization==='TE',count,tolerance_n2,output);
  const base=run(g,h,true);
  const window=run([...Array(p).fill(g[0]),...g,...Array(p).fill(g.at(-1))],h);
  const mesh=run(g.flatMap(x=>[x,x]),h/2);
  const warnings=[];
  for (const [name,r] of Object.entries({base,window,mesh})) {
    for (const d of r.diagnostics) {
      if (d.status==='unconverged' || d.status==='unresolved_cutoff')
        warnings.push({run:name,order:d.order,code:d.status});
      if (d.status!==base.diagnostics[d.order].status)
        warnings.push({run:name,order:d.order,code:'status_change'});
      if (r.diagnostics.some(b=>b.order!==d.order && Math.abs(b.margin_n2-d.margin_n2)<=2*tolerance_n2))
        warnings.push({run:name,order:d.order,code:'clustered_orders'});
    }
    if (r.box_count>count) warnings.push({run:name,code:'truncated_orders'});
  }
  for (const m of base.modes) {
    for (const [name,r] of Object.entries({window,mesh})) {
      const other=r.modes.find(x=>x.order===m.order);
      m[name+'_delta_n_eff']=other ? other.n_eff-m.n_eff : null;
      if (other && Math.abs(other.n_eff**2-m.n_eff**2)>=base.diagnostics[m.order].margin_n2)
        warnings.push({run:name,order:m.order,code:'cutoff_sensitive'});
    }
  }
  if (!positive(g.length*h)) throw new RangeError('unresolved window scale');
  const x_nm=array(g.length,i=>(i-(g.length-1)/2)*h);
  const face_x_nm=array(g.length-1,i=>x_nm[i]+h/2);
  return {method:'cell-centered-flux-sturm',wavelength_nm,polarization,index_profile:g,x_nm,face_x_nm,
    normalization_W_m:1,tolerance_n2,padding_cells:p,max_phase_step_rad:k*h*Math.max(...g),
    ...base,window,mesh,warnings};
};
