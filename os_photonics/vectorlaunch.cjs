'use strict';

const vectorchannel=require('./vectorchannel.cjs');
const focus=require('./focus.cjs');
const finite=Number.isFinite;
const pair=z=>Array.isArray(z) && z.length===2 && z.every(finite);
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const scale=([a,b],x)=>[x*a,x*b];
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const power=([a,b])=>a*a+b*b;

// The unit-power basis may not be exactly orthogonal. Solve both
// electric and magnetic dual systems instead of assuming identity.
function inverse(A) {
  const n=A.length;
  const M=A.map((row,i)=>row.concat(array(n,j=>Number(i===j))));
  for (let k=0;k<n;k++) {
    let p=k;
    for (let i=k+1;i<n;i++) if (Math.abs(M[i][k])>Math.abs(M[p][k])) p=i;
    [M[k],M[p]]=[M[p],M[k]];
    const pivot=M[k][k];
    if (!(Math.abs(pivot)>1e-12)) throw new RangeError('unresolved modal power basis');
    for (let j=k;j<2*n;j++) M[k][j]/=pivot;
    for (let i=0;i<n;i++) if (i!==k) {
      const a=M[i][k];
      for (let j=k;j<2*n;j++) M[i][j]-=a*M[k][j];
    }
  }
  return M.map(row=>row.slice(n));
}

module.exports=function vectorlaunch(input) {
  const {fields,focus:pupil,source,wavelength_nm,spacing_nm:h,z_nm=0}=input;
  if (typeof source!=='string' || !source.trim() || !finite(z_nm) ||
      (fields===undefined)===(pupil===undefined))
    throw new TypeError('require source and exactly one of fields or focus');
  const guide=vectorchannel(input);
  const {nx,ny,modes}=guide;
  const sites=[];
  for (let j=0;j<=ny;j++) for (let i=0;i<=nx;i++) {
    if (i<nx) sites.push({i,j,x:true,weight:j===0 || j===ny ? 0.5 : 1,
      point:[(i+0.5-nx/2)*h,(j-ny/2)*h,z_nm]});
    if (j<ny) sites.push({i,j,x:false,weight:i===0 || i===nx ? 0.5 : 1,
      point:[(i-nx/2)*h,(j+0.5-ny/2)*h,z_nm]});
  }
  function unpack(f) {
    for (const key of ['Ex_V_m','Ey_V_m','Hx_A_m','Hy_A_m']) {
      const u=f?.[key],x=key==='Ex_V_m'||key==='Hy_A_m';
      if (!Array.isArray(u) || u.length!==ny+Number(x) ||
          !u.every(row=>Array.isArray(row) && row.length===nx+Number(!x) && row.every(pair)))
        throw new TypeError('missing or invalid staggered '+key);
    }
    return {e:sites.map(({x,i,j})=>(x?f.Ex_V_m:f.Ey_V_m)[j][i]),
      w:sites.map(({x,i,j})=>x?f.Hy_A_m[j][i]:scale(f.Hx_A_m[j][i],-1))};
  }
  let sample, illumination=null;
  if (pupil!==undefined) {
    if (!pupil || 'points_nm' in pupil ||
        (pupil.wavelength_nm!==undefined && pupil.wavelength_nm!==wavelength_nm))
      throw new TypeError('focus must share wavelength and use automatic edge points');
    const r=focus({...pupil,wavelength_nm,points_nm:sites.map(s=>s.point)});
    illumination={pupil_power_w:r.pupil_power_w,diagnostics:r.diagnostics};
    sample={e:r.samples.map((s,i)=>s.e_v_m[sites[i].x?0:1]),
      w:r.samples.map((s,i)=>sites[i].x?s.h_a_m[1]:scale(s.h_a_m[0],-1))};
  } else sample=unpack(fields);

  // w = (Hy,-Hx). Flux uses real part of e times conjugated w.
  const measure=0.5*(h*1e-9)**2;
  const flux=(e,w)=>measure*e.reduce((s,[r,t],i)=>s+
    sites[i].weight*(r*w[i][0]+t*w[i][1]),0);
  const info={method:'vector-port-dual-overlap',source,wavelength_nm,z_nm,spacing_nm:h,
    nx,ny,illumination,input_net_W:flux(sample.e,sample.w),diagnostics:guide.diagnostics};
  if (!finite(info.input_net_W)) throw new RangeError('unresolved input power');
  if (!modes.length) return {...info,status:'no_resolved_modes',modes:[]};
  const basis=modes.map(m=>unpack(m.fields));
  const G=basis.map(a=>basis.map(b=>flux(a.e,b.w)));
  const inv=inverse(G);
  const inf=A=>Math.max(...A.map(row=>row.reduce((s,x)=>s+Math.abs(x),0)));
  const condition_inf=inf(G)*inf(inv);
  if (!(condition_inf<1e10)) throw new RangeError('ill-conditioned modal power basis');
  function test(field,realBasis) {
    return field.reduce((s,z,i)=>add(s,scale(z,measure*sites[i].weight*realBasis[i][0])),[0,0]);
  }
  const electric=basis.map(({w})=>test(sample.e,w));
  const magnetic=basis.map(({e})=>test(sample.w,e));
  const projected=modes.map(({order,n_eff,beta_rad_m,mesh_delta_n_eff,window_delta_n_eff},i)=>{
    const e=electric.reduce((s,z,j)=>add(s,scale(z,inv[j][i])),[0,0]);
    const w=magnetic.reduce((s,z,j)=>add(s,scale(z,inv[i][j])),[0,0]);
    const forward=scale(add(e,w),0.5), backward=scale(sub(e,w),0.5);
    return {order,n_eff,beta_rad_m,mesh_delta_n_eff,window_delta_n_eff,
      forward,backward,forward_W:power(forward),backward_W:power(backward)};
  });
  function synthesize(key,direction) {
    return sites.map((_,i)=>basis.reduce((s,b,j)=>add(s,
      scale(projected[j][direction],b[key][i][0])),[0,0]));
  }
  const ef=synthesize('e','forward'), wf=synthesize('w','forward');
  const eb=synthesize('e','backward'), wb=synthesize('w','backward');
  const e=ef.map((v,i)=>add(v,eb[i])),w=wf.map((v,i)=>sub(v,wb[i]));
  const er=sample.e.map((v,i)=>sub(v,e[i])),wr=sample.w.map((v,i)=>sub(v,w[i]));
  const norm2=f=>f.reduce((s,z,i)=>s+sites[i].weight*power(z),0);
  const ratio=(r,f)=>norm2(f)>0 ? norm2(r)/norm2(f) : null;
  const forward_W=flux(ef,wf), backward_W=flux(eb,wb);
  const projected_net_W=flux(e,w), residual_net_W=flux(er,wr);
  const balance_error_W=info.input_net_W-projected_net_W-residual_net_W;
  const interference_W=projected_net_W-forward_W+backward_W;
  const residual_E_fraction=ratio(er,sample.e),residual_H_fraction=ratio(wr,sample.w);
  if (![forward_W,backward_W,projected_net_W,residual_net_W,balance_error_W,
    interference_W,residual_E_fraction??0,residual_H_fraction??0].every(finite))
    throw new RangeError('unresolved overlap scale');
  const residual_fields={Ex_V_m:grid(nx,ny+1),Hy_A_m:grid(nx,ny+1),
    Ey_V_m:grid(nx+1,ny),Hx_A_m:grid(nx+1,ny)};
  function grid(width,height) { return array(height,()=>Array(width)); }
  sites.forEach(({i,j,x},t)=>{
    residual_fields[x?'Ex_V_m':'Ey_V_m'][j][i]=er[t];
    residual_fields[x?'Hy_A_m':'Hx_A_m'][j][i]=x ? wr[t] : scale(wr[t],-1);
  });
  return {...info,residual_fields,status:'projected',modes:projected,power_gram:G,condition_inf,
    forward_W,backward_W,interference_W,projected_net_W,residual_net_W,
    residual_E_fraction,residual_H_fraction,balance_error_W};
};
