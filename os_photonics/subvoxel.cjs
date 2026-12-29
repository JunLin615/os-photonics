"use strict";
const voxel=require("./voxeliter.cjs");
const pi=Math.PI;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],x)=>[a*x,b*x];
const conj=([a,b])=>[a,-b];
const abs2=([a,b])=>a*a+b*b;
const phase=x=>[Math.cos(x),Math.sin(x)];
const positive=x=>Number.isFinite(x)&&x>0;
const divide=(x,y)=>scale(mul(x,conj(y)),1/abs2(y));
const zero=()=>[0,0];
const norm=a=>Math.sqrt(a.reduce((t,z)=>t+abs2(z),0));
const nodes=voxel.quadrature(8);
function integrate(end,N,visit) {
  const h=end/(2*N);
  for(let i=0;i<N;i++) for(const {mu,weight} of nodes)
    visit((2*i+1+mu)*h,h*weight);
}

// Contour from i infinity to zero then one, split at the glass light line.
// The last interval is real in the reflected dyadic after azimuth averaging.
function contour(m,N,visit,tail) {
  const U=Math.sqrt((m-1)*(m+1));
  function emit(w,v,q,W,kind) {
    const rs=divide(sub(w,v),add(w,v));
    const rp=divide(sub(scale(w,m*m),v),add(scale(w,m*m),v));
    visit(w,v,q,W,kind,rs,rp);
  }
  integrate(U?Math.asinh(1/U):1,N,(t,W)=>{
    const w=U?U*Math.sinh(t):t,v=Math.hypot(w,U);
    emit([w,0],[v,0],Math.sqrt(Math.max(0,1-w*w)),W*(U?v:1),"ordinary");
  });
  if (!U) return;
  integrate(pi/2,N,(a,W)=>{
    const u=U*Math.sin(a),v=U*Math.cos(a);
    emit([0,u],[v,0],Math.hypot(1,u),W*v,"supercritical");
  });
  if(tail) integrate(tail.end,tail.panels,(a,W)=>{
    const u=U*Math.cosh(a),v=U*Math.sinh(a);
    emit([0,u],[0,v],Math.hypot(1,u),W*v,"tail");
  });
}

// Azimuthal averages of exp(i t cos(phi)) times 1, cos², cos.
// Paired opposite directions give real, real and purely imaginary results.
const tables=new Map();
function angular(t) {
  if (!t) return [1,.5,0];
  const n=8*Math.ceil((t+30)/16);
  if (!tables.has(n)) tables.set(n,array(n,j=>Math.cos((j+.5)*pi/(2*n))));
  let a=0,b=0,c=0;
  for(const u of tables.get(n)) {
    const f=Math.cos(t*u);
    a+=f; b+=f*u*u; c+=Math.sin(t*u)*u;
  }
  return [a/n,b/n,c/n];
}

// Cylindrical components for a target displaced from a source.
// H=k(z_i+z_j), r=k|rho_i-rho_j|. Returned units k³.
function green(m,H,r,N) {
  let L=zero(),T=zero(),Z=zero(),C=zero();
  if(m===1) return [L,T,Z,C];
  const U=Math.sqrt((m-1)*(m+1));
  const tail={end:Math.acosh(1+40/(U*H)),panels:N*(2+Math.ceil(r/H))};
  contour(m,N,(w,v,q,W,kind,rs,rp)=>{
    const [a,b,c]=angular(q*r);
    const f=kind==="ordinary"?scale(mul([0,1],phase(w[0]*H)),W):
      [W*Math.exp(-w[1]*H),0];
    const s=mul(f,rs),p=mul(f,rp),pw=mul(p,w),p2=mul(pw,w);
    L=add(L,sub(scale(s,a-b),scale(p2,b)));
    T=add(T,sub(scale(s,b),scale(p2,a-b)));
    Z=add(Z,scale(p,a*q*q));
    C=sub(C,mul(pw,[0,q*c]));
  },tail);
  return [L,T,Z,C];
}

function operator(sites,m,k,N) {
  const cache=new Map();
  let error=0;
  const blocks=sites.map(a=>sites.map(b=>{
    const X=k*(a[0]-b[0]),Y=k*(a[1]-b[1]),r=Math.hypot(X,Y),H=k*(a[2]+b[2]);
    if (!(H>=.01&&H<=24&&r<=6&&r/H<=4))
      throw Error("pair outside supported height or lateral span");
    const key=r+","+H;
    if (!cache.has(key)) {
      const fine=green(m,H,r,2*N),coarse=green(m,H,r,N);
      const change=norm(fine.map((v,l)=>sub(v,coarse[l])))/(1+norm(fine));
      error=Math.max(error,change);
      cache.set(key,fine);
    }
    const [L,T,Z,C]=cache.get(key);
    const u=r?X/r:1,v=r?Y/r:0,D=sub(L,T),A=scale(C,u),B=scale(C,v);
    return [add(T,scale(D,u*u)),scale(D,u*v),A,scale(D,u*v),
      add(T,scale(D,v*v)),B,scale(A,-1),scale(B,-1),Z];
  }));
  function apply(moments) {
    return blocks.map(row=>{
      const E=array(3,zero);
      row.forEach((G,j)=>{
        const p=moments[j].moment_nm3;
        for(let a=0;a<3;a++) for(let b=0;b<3;b++) E[a]=add(E[a],mul(G[3*a+b],p[b]));
      });
      return E.map(z=>scale(z,k**3));
    });
  }
  return {apply,green_change:error,distinct_pairs:cache.size};
}

// Far powers directly from angular radiation, independent of the pair
// matrix and extinction. The upward p vector has reversed radial sign.
function radiate(moments,k,m,N,M) {
  let upper_nm2=0,ordinary_nm2=0,supercritical_nm2=0;
  const angles=array(M,j=>phase(2*pi*(j+.5)/M));
  const [x0,y0]=moments[0].center_nm;
  contour(m,N,(w,v,q,W,kind,rs,rp)=>{
    const ordinary=kind==="ordinary";
    const ts=divide(scale(w,2),add(v,w)),tp=divide(scale(w,2*m),add(v,scale(w,m*m)));
    const factor=2*pi*k**4*W/M;
    for (const [a,b] of angles) {
      let S=zero(),P=zero(),Su=zero(),Pu=zero();
      for (const {center_nm:[x,y,z],moment_nm3:[px,py,pz]} of moments) {
        const lateral=-k*q*(a*(x-x0)+b*(y-y0)),Z=k*z;
        const down=scale(phase(lateral+Z*w[0]),Math.exp(-Z*w[1]));
        const s=sub(scale(py,a),scale(px,b)),p=mul(w,add(scale(px,a),scale(py,b)));
        const normal=scale(pz,q);
        S=add(S,mul(down,s));
        P=add(P,mul(down,add(p,normal)));
        if (ordinary) {
          const up=phase(lateral-Z*w[0]);
          Su=add(Su,mul(up,s));
          Pu=add(Pu,mul(up,sub(normal,p)));
        }
      }
      const lower=factor*v[0]/(w[0]+w[1])*(abs2(mul(ts,S))+abs2(mul(tp,P)));
      if (ordinary) {
        ordinary_nm2+=lower;
        upper_nm2+=factor*(abs2(add(Su,mul(rs,S)))+abs2(add(Pu,mul(rp,P))));
      } else supercritical_nm2+=lower;
    }
  });
  return {upper_nm2,ordinary_nm2,supercritical_nm2,
    scattering_nm2:upper_nm2+ordinary_nm2+supercritical_nm2};
}

module.exports=function subvoxel(input) {
  const {wavelength_nm,substrate_n:g,background_n:host=1,panels:N=3,
    azimuth_nodes:M=12,feedback_steps:limit=12,feedback_rtol:tol=1e-7,
    quadrature_rtol=1e-5,sphere,cells,pitch_nm,origin_nm,polarization="x"}=input;
  const k=2*pi*host/wavelength_nm,m=g/host,R=(1-m)/(1+m);
  if (![wavelength_nm,host,g,tol,quadrature_rtol].every(positive)||m<1||m>4||
      !Number.isInteger(N)||N<1||N>8||!Number.isInteger(M)||M<6||M>48||
      !Number.isInteger(limit)||limit<0||limit>32||tol>=1||quadrature_rtol>=1||
      !["x","y"].includes(polarization)||input.direction!==undefined||
      (input.angle_deg!==undefined&&input.angle_deg!==0)||
      (sphere!==undefined&&!(sphere?.center_nm?.[2]>sphere.radius_nm)))
    throw Error("invalid normal incidence, sphere clearance, substrate or numerical controls");
  // voxeliter's free-space far integral is not a power diagnostic for
  // this boundary problem. Reintegrate all channels after feedback.
  const request={sphere,cells,pitch_nm,origin_nm,wavelength_nm,background_n:host,
    max_cells:64,max_iterations:input.max_iterations??80,restart:input.restart??12,
    rtol:input.rtol??1e-10,polar_nodes:6,azimuth_nodes:12,balance_rtol:1};
  function drive([x,y,z]) {
    if (!(sphere||z>pitch_nm/2)) throw Error("cubes must lie wholly above the interface");
    const e=add(phase(-k*z),scale(phase(k*z),R));
    return polarization==="x"?[e,zero(),zero()]:[zero(),e,zero()];
  }
  const history=[];
  let result=voxel.focus(request,drive);
  function failure() {
    return {status:result.status==="over_budget"?"over_budget":"inner_unresolved",
      inner_status:result.status,budget:result.budget,residual:result.residual,history};
  }
  if (result.status!=="converged") return failure();
  const sites=result.moments.map(x=>x.center_nm);
  const active=operator(sites,m,k,N);
  const external=sites.map(drive);
  const lookup=new Map(sites.map((v,i)=>[v.join(','),i]));
  if(lookup.size!==sites.length) throw Error('unresolved site coordinates');
  let previous=sites.map(()=>array(3,zero)),work_nm2=0;
  for(let j=0;j<=limit;j++) {
    const reflected=active.apply(result.moments);
    const step=Math.max(...reflected.map((row,i)=>
      norm(row.map((z,a)=>sub(z,previous[i][a])))));
    work_nm2=0;
    result.moments.forEach(({moment_nm3},i)=>moment_nm3.forEach((p,a)=>{
      work_nm2+=4*pi*k*mul(conj(external[i][a]),p)[1];
    }));
    history.push({step,work_nm2,absorption_nm2:result.absorption_nm2,
      iterations:result.iterations,residual:result.residual});
    if (!Number.isFinite(step)) throw Error("divergent feedback");
    if (step<=tol||j===limit) break;
    result=voxel.focus(request,r=>{
      const index=lookup.get(r.join(','));
      return external[index].map((z,a)=>add(z,reflected[index][a]));
    });
    if (result.status!=="converged") return failure();
    previous=reflected;
  }
  const {absorption_nm2,moments}=result;
  const fine=radiate(moments,k,m,2*N,2*M),coarse=radiate(moments,k,m,N,M);
  const angular_change=Math.max(...Object.keys(fine).map(key=>Math.abs(fine[key]-coarse[key])))/
    Math.max(Number.MIN_VALUE,fine.scattering_nm2);
  const balance_error_nm2=work_nm2-absorption_nm2-fine.scattering_nm2;
  const balance=Math.abs(balance_error_nm2)/Math.max(Number.MIN_VALUE,absorption_nm2+fine.scattering_nm2);
  const {green_change,distinct_pairs}=active;
  if (![work_nm2,balance,green_change,angular_change].every(Number.isFinite))
    throw Error("nonfinite interface solution");
  const status=history.at(-1).step>tol?"feedback_unresolved":
    Math.max(green_change,angular_change)>quadrature_rtol?"quadrature_unresolved":
      balance>quadrature_rtol?"power_unresolved":"computed";
  return {status,history,work_nm2,absorption_nm2,...fine,balance_error_nm2,
    diagnostics:{...result.diagnostics,grid_refinement_verified:false,green_change,distinct_pairs,angular_change,balance,
      feedback_rtol:tol,quadrature_rtol,panels:2*N,azimuth_nodes:2*M},
    ...(sphere?{sphere:result.sphere}:{}),moments};
};
