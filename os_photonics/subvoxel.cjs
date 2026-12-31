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
function green(m,H,r,N,stack) {
  let L=zero(),T=zero(),Z=zero(),C=zero();
  if(m===1&&!stack) return [L,T,Z,C];
  const U=Math.sqrt((m-1)*(m+1));
  const tail={end:Math.acosh(1+40/(U*H)),panels:N*(2+Math.ceil(r/H))};
  function visit(w,v,q,W,kind,rs,rp,mode) {
    if(stack) ({rs,rp}=stack.at(w,v,q,mode));
    const [a,b,c]=angular(q*r);
    const f=kind==="ordinary"?scale(mul([0,1],phase(w[0]*H)),W):
      scale(Array.isArray(W)?W:[W,0],Math.exp(-w[1]*H));
    const s=mul(f,rs),p=mul(f,rp),pw=mul(p,w),p2=mul(pw,w);
    L=add(L,sub(scale(s,a-b),scale(p2,b)));
    T=add(T,sub(scale(s,b),scale(p2,a-b)));
    Z=add(Z,scale(p,a*q*q));
    C=sub(C,mul(pw,[0,q*c]));
  }
  contour(m,N,visit,stack?.modes?null:tail);
  if(stack?.modes) require("./focus_slab.cjs").tail(stack,integrate,tail.panels,H,
    (u,W,mode)=>visit([0,u],[0,Math.sqrt((u-U)*(u+U))],Math.hypot(1,u),W,"tail",null,null,mode));
  return [L,T,Z,C];
}

// Principal-value free-space operator on a ball with a linear source.
// Solve for the correction to voxeliter's exact constant-source rows.
function affine(blocks,sites,k,sphere,moments) {
  const R=sphere.radius_nm,K=k*R,V=4*pi/3;
  const X=sites.map(site=>site.map((v,a)=>(v-sphere.center_nm[a])/R));
  const weights=moments.map(c=>c.material_volume_nm3/(R**3*V));
  const P=Math.cos(K)+K*Math.sin(K),Q=P-K*K*Math.cos(K)/3;
  const transpose=l=>l%3*3+Math.floor(l/3);
  // j_l(q)/q^l by power series.
  function radial(l,q) {
    let v=1;
    for(let j=1;j<=l;j++) v/=2*j+1;
    let sum=v;
    for(let j=1;j<=20;j++) {
      v*=-q*q/(2*j*(2*l+2*j+1));
      sum+=v;
    }
    return sum;
  }
  // D is the real dyadic response missing for source coordinate d.
  // Subtract X_i[d] times the constant-source row: this cancels the
  // singular term, leaving an ordinary sum in X_j[d]-X_i[d].
  const D=X.map((x,i)=>{
    const q=K*Math.hypot(...x);
    const j0=radial(0,q),j1=radial(1,q),j2=radial(2,q),j3=radial(3,q);
    const u=Q*(3*j1-3*j2)-P*(j0-j1);
    const v=K*K*(Q*3*j3-P*j2);
    const diff=array(9,l=>array(3,d=>{
      const a=Math.floor(l/3),b=l%3;
      return 4*pi*(x[d]*((a===b?u:0)+v*x[a]*x[b])
        -3*Q*j2*((a===d?x[b]:0)+(b===d?x[a]:0)));
    }));
    X.forEach((y,j)=>{
      if (i===j) return;
      const z=y.map((t,a)=>t-x[a]),r=Math.hypot(...z),t=K*r;
      const A=(t*t-1)*Math.cos(t)-t*Math.sin(t);
      const B=(3-t*t)*Math.cos(t)+3*t*Math.sin(t);
      for(let a=0;a<3;a++) for(let b=0;b<3;b++) {
        const G=weights[j]*V/r**3*((a===b?A:0)+B*z[a]*z[b]/(r*r));
        for(let d=0;d<3;d++) diff[3*a+b][d]-=G*z[d];
      }
    });
    return diff;
  });
  // The sphere sites have zero first moment and second moment I/5.
  // Use a reciprocal completion and remove the doubly counted projection.
  const mean=array(9,l=>array(3,d=>array(3,e=>D.reduce((s,row,i)=>
    s+weights[i]*(X[i][d]*row[l][e]+X[i][e]*row[transpose(l)][d])/2,0))));
  let before=0,after=0;
  blocks.forEach((row,i)=>{
    const left=D[i].map(t=>t.slice());
    row.forEach((G,j)=>G.forEach((z,l)=>{
      let value=0;
      for(let d=0;d<3;d++) {
        value+=5*(D[i][l][d]*X[j][d]+X[i][d]*D[j][transpose(l)][d]);
        for(let e=0;e<3;e++) value-=25*X[i][d]*mean[l][d][e]*X[j][e];
      }
      z[0]+=value/(K**3*V);
      for(let d=0;d<3;d++) left[l][d]-=weights[j]*value*X[j][d];
    }));
    before=Math.max(before,Math.hypot(...D[i].flat()));
    after=Math.max(after,Math.hypot(...left.flat()));
  });
  if(!Number.isFinite(before+after)) throw Error("unresolved linear-source interaction");
  return {before,after};
}

// For a reciprocal isotropic interface Gji = transpose(Gij), without
// conjugation. Keep each ordered component once per unordered site pair.
function packedOperator(sites,block,k) {
  const n=sites.length,data=new Float64Array(9*n*(n+1));
  let cursor=0;
  sites.forEach((target,i)=>{
    for(let j=0;j<=i;j++) for(const [re,im] of block(target,sites[j])) {
      data[cursor++]=re;
      data[cursor++]=im;
    }
  });
  function apply(moments) {
    const field=array(n,()=>array(3,zero));
    let offset=0;
    for(let i=0;i<n;i++) for(let j=0;j<=i;j++) {
      const p=moments[j].moment_nm3,q=moments[i].moment_nm3;
      for(let a=0;a<3;a++) for(let b=0;b<3;b++) {
        const r=data[offset++],s=data[offset++];
        field[i][a][0]+=r*p[b][0]-s*p[b][1];
        field[i][a][1]+=s*p[b][0]+r*p[b][1];
        if(i!==j) {
          field[j][b][0]+=r*q[a][0]-s*q[a][1];
          field[j][b][1]+=s*q[a][0]+r*q[a][1];
        }
      }
    }
    return field.map(row=>row.map(z=>scale(z,k**3)));
  }
  return {apply,packed_bytes:data.byteLength};
}

function operator(sites,m,k,N,sphere,moments,uniform,linear,stack,packed) {
  const cache=new Map();
  let error=0;
  function block(a,b) {
    const X=k*(a[0]-b[0]),Y=k*(a[1]-b[1]),r=Math.hypot(X,Y),H=k*(a[2]+b[2]);
    if (!(H>=.01&&H<=24&&r<=6&&r/H<=4))
      throw Error("pair outside supported height or lateral span");
    const key=r+","+H;
    if (!cache.has(key)) {
      const fine=green(m,H,r,2*N,stack),coarse=green(m,H,r,N,stack);
      const change=norm(fine.map((v,l)=>sub(v,coarse[l])))/(1+norm(fine));
      error=Math.max(error,change);
      cache.set(key,fine);
    }
    const [L,T,Z,C]=cache.get(key);
    const u=r?X/r:1,v=r?Y/r:0,D=sub(L,T),A=scale(C,u),B=scale(C,v);
    return [add(T,scale(D,u*u)),scale(D,u*v),A,scale(D,u*v),
      add(T,scale(D,v*v)),B,scale(A,-1),scale(B,-1),[...Z]];
  }
  const probe=point=>({blocks:sites.map(site=>block(point,site)),change:error});
  if(packed) return {...packedOperator(sites,block,k),green_change:error,distinct_pairs:cache.size,probe};
  const blocks=sites.map(a=>sites.map(b=>block(a,b)));
  let consistency;
  if(uniform) {
    // The reflected dyadic solves the homogeneous Helmholtz equation
    // in the source ball. Its uniform volume average is known exactly.
    const x=k*sphere.radius_nm;
    const F=x<.1?1-x*x/10+x**4/280-x**6/15120:3*(Math.sin(x)-x*Math.cos(x))/x**3;
    const total=moments.reduce((s,c)=>s+c.material_volume_nm3,0);
    const w=moments.map(c=>c.material_volume_nm3/total);
    const average=row=>array(9,l=>row.reduce((s,G,j)=>s+w[j]*G[l][0],0));
    const exact=sites.map(a=>block(a,sphere.center_nm).map(z=>F*z[0]));
    const diff=row=>row.map((G,i)=>average(G).map((v,l)=>exact[i][l]-v));
    const transpose=l=>3*(l%3)+Math.floor(l/3);
    const D=diff(blocks);
    const mean=array(9,l=>D.reduce((s,G,i)=>s+w[i]*(G[l]+G[transpose(l)])/2,0));
    // Symmetric correction on volume-weighted polarization densities.
    // The term with transposed indices restores pair reciprocity.
    blocks.forEach((row,i)=>row.forEach((G,j)=>G.forEach((v,l)=>{
      v[0]+=D[i][l]+D[j][transpose(l)]-mean[l];
    })));
    const metric=rows=>Math.max(...rows.map((row,i)=>Math.hypot(...row)/(1+Math.hypot(...exact[i]))));
    const before=metric(D),after=metric(diff(blocks));
    if(!Number.isFinite(before+after)) throw Error("unresolved sphere reflection average");
    consistency={before,after,form_factor:F};
  }
  const gradient=linear?affine(blocks,sites,k,sphere,moments):undefined;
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
  return {apply,green_change:error,distinct_pairs:cache.size,consistency,gradient,probe};
}

// Far powers directly from angular radiation, independent of the pair
// matrix and extinction. The upward p vector has reversed radial sign.
function angularSpectrum(moments,k) {
  const [x0,y0]=moments[0].center_nm;
  return (w,q,a,b,ordinary)=>{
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
    return {S,P,Su,Pu};
  };
}

// At each fixed polar node the pair terms are degree-two trigonometric
// polynomials times exp(i t cos(phi-phi0)). Interpolate the exponential
// at n Chebyshev roots. n=M-2 leaves all retained harmonics below M.
function aliasBudget(moments,k,M) {
  const span=d=>{
    const v=moments.map(p=>p.center_nm[d]);
    return Math.max(...v)-Math.min(...v);
  };
  const diameter=Math.hypot(span(0),span(1));
  const weights=moments.map(v=>[norm(v.moment_nm3),k*v.center_nm[2]]);
  const bounds={upper_nm2:0,ordinary_nm2:0,supercritical_nm2:0};
  function accumulate(q,w,v,rs,rp,ts,tp,W,ordinary) {
    const amplitude=weights.reduce((s,[p,z])=>s+p*Math.exp(-z*w[1]),0);
    const t=k*q*diameter;
    let remainder=2;
    for(let j=1;j<=M-2;j++) remainder*=t/(2*j);
    // Twice the uniform interpolation remainder for integral vs nodes.
    const factor=4*pi*k**4*W*amplitude**2*Math.min(1,remainder);
    const lower=factor*v[0]/(w[0]+w[1])*(abs2(ts)+abs2(tp)*(abs2(w)+q*q));
    if(ordinary) {
      bounds.ordinary_nm2+=lower;
      bounds.upper_nm2+=factor*((1+Math.sqrt(abs2(rs)))**2+
        (1+Math.sqrt(abs2(rp)))**2*(abs2(w)+q*q));
    } else bounds.supercritical_nm2+=lower;
  }
  function guided({u,q,residue,polarization}) {
    const amplitude=weights.reduce((s,[p,z])=>s+p*Math.exp(-z*u),0);
    bounds.guided_nm2=(bounds.guided_nm2??0)+4*pi*pi*k**4*residue*amplitude**2*
      (polarization==="TM"?u*u+q*q:1)*angularError(k*q*diameter,2,M,2*pi);
  }
  return {accumulate,bounds,guided};
}

function radiate(spectrum,k,m,N,M,budget,stack) {
  let upper_nm2=0,ordinary_nm2=0,supercritical_nm2=0;
  const angles=array(M,j=>phase(2*pi*(j+.5)/M));
  contour(m,N,(w,v,q,W,kind,rs,rp)=>{
    const ordinary=kind==="ordinary";
    let ts=divide(scale(w,2),add(v,w)),tp=divide(scale(w,2*m),add(v,scale(w,m*m)));
    if(stack) ({rs,rp,ds:ts,dp:tp}=stack.at(w,v,q));
    budget?.accumulate(q,w,v,rs,rp,ts,tp,W,ordinary);
    const factor=2*pi*k**4*W/M;
    for (const [a,b] of angles) {
      const {S,P,Su,Pu}=spectrum(w,q,a,b,ordinary);
      const lower=factor*v[0]/(w[0]+w[1])*(abs2(mul(ts,S))+abs2(mul(tp,P)));
      if (ordinary) {
        ordinary_nm2+=lower;
        upper_nm2+=factor*(abs2(add(Su,mul(rs,S)))+abs2(add(Pu,mul(rp,P))));
      } else supercritical_nm2+=lower;
    }
  });
  if(stack?.modes) {
    let guided_nm2=0;
    for(const mode of stack.modes) {
      budget.guided(mode);
      const {u,q,residue,polarization}=mode;
      let sum=0;
      for(const [a,b] of angles) {
        const {S,P}=spectrum([0,u],q,a,b,false);
        sum+=abs2(polarization==="TM"?P:S);
      }
      mode.area_nm2=4*pi*pi*k**4*residue*sum/M;
      guided_nm2+=mode.area_nm2;
    }
    return {upper_nm2,ordinary_nm2,supercritical_nm2,guided_nm2,
      scattering_nm2:upper_nm2+ordinary_nm2+supercritical_nm2+guided_nm2};
  }
  return {upper_nm2,ordinary_nm2,supercritical_nm2,
    scattering_nm2:upper_nm2+ordinary_nm2+supercritical_nm2};
}

function jonesVector(p) {
  if(p==="x") return [[1,0],[0,0]];
  if(p==="y") return [[0,0],[1,0]];
  if (!Array.isArray(p)||p.length!==2||
      !p.every(z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite)))
    throw Error("expected x, y or two complex Jones components");
  const n=Math.hypot(...p.flat());
  if (!positive(n)) throw Error("zero or nonfinite polarization");
  return p.map(z=>z.map(t=>t/n));
}

// Downward Weyl expansion in host longitudinal cosine w. Transmitting
// into glass replaces the outgoing p vector by (v e_r + q e_z)/m,
// leaving the source-side projection (w e_r + q e_z) unchanged.
function glassProbe(point,moments,pupil,k,m,N) {
  const rows={ordinary:array(3,zero),supercritical:array(3,zero),evanescent:array(3,zero)};
  const inside=-point[2]<pupil.stack?.depth;
  if(inside) rows.scattered_h=array(3,zero);
  let nearest_nm=Infinity,change=0;
  for(const {center_nm:[x,y,z],moment_nm3:p} of moments) {
    const X=k*(point[0]-x),Y=k*(point[1]-y),r=Math.hypot(X,Y),H=k*z;
    const offset=-point[2]-(pupil.stack?.depth??0),D=k*Math.max(0,offset);
    if(!(H>=.005&&H+D<=24&&r<=6&&r/H<=4))
      throw Error("glass probe outside supported height or lateral span");
    nearest_nm=Math.min(nearest_nm,Math.hypot(r,H-k*point[2])/k);
    const A=r?X/r:1,B=r?Y/r:0,U=Math.sqrt((m-1)*(m+1));
    const radial=add(scale(p[0],A),scale(p[1],B)),tangent=sub(scale(p[1],A),scale(p[0],B));
    function evaluate(n) {
      const fields={ordinary:array(3,zero),supercritical:array(3,zero),evanescent:array(3,zero)};
      if(inside) fields.scattered_h=array(3,zero);
      function visit(w,v,q,W,kind,rs,rp,mode) {
        const row=fields[kind==="tail"?"evanescent":kind];
        const [a,b,c]=angular(q*r);
        const f=mul(phase(w[0]*H+v[0]*D+(kind==="ordinary"?pi/2:0)),
          scale(Array.isArray(W)?W:[W,0],k**3*Math.exp(-w[1]*H-v[1]*D)));
        const stack=pupil.stack?.at(w,v,q,mode);
        const local=offset<0?stack.inside(-point[2],false):null;
        const s=mul(f,local?local.s:stack?stack.ds:add([1,0],rs));
        const t=local?mul(f,local.normal):stack?scale(mul(f,stack.dp),1/m):scale(mul(f,add([1,0],rp)),1/(m*m));
        const vw=mul(local?mul(f,local.t):mul(t,v),w),cross=mul(t,[0,q*c]);
        const vertical=local?mul(mul(f,local.t),[0,q*c]):mul(cross,v);
        const L=add(mul(radial,add(scale(s,a-b),scale(vw,b))),mul(p[2],vertical));
        const T=mul(tangent,add(scale(s,b),scale(vw,a-b)));
        const Z=add(mul(radial,mul(cross,w)),mul(p[2],scale(t,q*q*a)));
        row[0]=add(row[0],sub(scale(L,A),scale(T,B)));
        row[1]=add(row[1],add(scale(L,B),scale(T,A)));
        row[2]=add(row[2],Z);
        if(local) {
          // For downward waves Zhost H = (current e_r + q s e_z) S - h e_t P.
          const R=mul(f,local.current),T=mul(f,local.h),Tw=mul(T,w);
          const l=mul(tangent,add(scale(R,b),scale(Tw,a-b)));
          const t=sub(scale(mul(radial,add(scale(R,a-b),scale(Tw,b))),-1),
            mul(p[2],mul(T,[0,q*c])));
          const h=fields.scattered_h;
          h[0]=add(h[0],sub(scale(l,A),scale(t,B)));
          h[1]=add(h[1],add(scale(l,B),scale(t,A)));
          h[2]=add(h[2],mul(tangent,mul(s,[0,q*c])));
        }
      }
      const panels=n*(2+Math.ceil(r/H));
      contour(m,n,visit,U&&!pupil.stack?.modes?{end:Math.acosh(1+40/(U*H)),panels}:null);
      // With equal indices the two branch points coalesce. Continue
      // from w=0 to i infinity using u=sinh(t), w=v=i u.
      if(pupil.stack?.modes) require("./focus_slab.cjs").tail(pupil.stack,integrate,panels,H+D,
        (u,W,mode)=>visit([0,u],[0,Math.sqrt((u-U)*(u+U))],Math.hypot(1,u),W,"tail",null,null,mode));
      else if(!U) integrate(Math.asinh(40/(H+D)),panels,(t,W)=>{
        const w=[0,Math.sinh(t)],q=Math.cosh(t);
        visit(w,w,q,W*q,"tail",zero(),zero());
      });
      return fields;
    }
    const coarse=evaluate(N),fine=evaluate(2*N);
    for(const key of Object.keys(rows)) {
      const delta=norm(fine[key].map((v,i)=>sub(v,coarse[key][i])));
      change=Math.max(change,delta/(1+norm(fine[key])));
      rows[key]=rows[key].map((v,i)=>add(v,fine[key][i]));
    }
  }
  const background=pupil.glass(point);
  const transmitted=rows.ordinary.map((z,i)=>add(z,add(rows.supercritical[i],rows.evanescent[i])));
  const total=background.empty.map((z,i)=>add(z,transmitted[i]));
  if(inside) rows.total_h=background.empty_h.map((z,i)=>add(z,rows.scattered_h[i]));
  return {point_nm:point,nearest_nm,...background,...rows,transmitted,total,green_change:change};
}

// Keep probe quadrature diagnostics independent of
// the source solve so that adding a readout cannot invalidate the heat map.
function focusedNear(input,moments,active,k,m,jones,tol) {
  const points=input.near_nm;
  if(!input.glass_pupil||input.sphere||!Array.isArray(points)||!points.length||points.length>256)
    throw Error("near_nm requires 1..256 exterior probes and a focused cube grid");
  const pupil=require("./glasspupil.cjs").focus(input,jones,k,m);
  const rows=points.map(point=>{
    if(!Array.isArray(point)||point.length!==3||!point.every(Number.isFinite))
      throw Error("provide finite [x,y,z] probes");
    if(point[2]<0) return glassProbe(point,moments,pupil,k,m,input.panels??3);
    const {blocks,change}=active.probe(point);
    const direct=array(3,zero),reflected=array(3,zero);
    let nearest_nm=Infinity;
    moments.forEach(({center_nm,moment_nm3:p},j)=>{
      const d=point.map((x,a)=>x-center_nm[a]);
      if(Math.max(...d.map(Math.abs))<=input.pitch_nm/2)
        throw Error("near probe touches an occupied cube");
      const r=Math.hypot(...d),u=d.map(x=>x/r),t=k*r;
      nearest_nm=Math.min(nearest_nm,r);
      const f=scale(phase(t),1/r**3);
      const radial=p.reduce((v,z,b)=>add(v,scale(z,u[b])),zero());
      for(let a=0;a<3;a++) {
        const g=add(mul([t*t-1,t],p[a]),scale(mul([3-t*t,-3*t],radial),u[a]));
        direct[a]=add(direct[a],mul(f,g));
        for(let b=0;b<3;b++)
          reflected[a]=add(reflected[a],scale(mul(blocks[j][3*a+b],p[b]),k**3));
      }
    });
    const empty=pupil.drive(point);
    const total=empty.map((z,i)=>add(z,add(direct[i],reflected[i])));
    return {point_nm:point,nearest_nm,empty,direct,reflected,total,green_change:change};
  });
  const {radial_change,azimuth_change}=pupil.diagnostics;
  const error=Math.max(radial_change,azimuth_change,...rows.map(r=>r.green_change));
  return {status:error>tol?"quadrature_unresolved":"computed",rows,radial_change,azimuth_change,
    reference_W_m2:input.heat.irradiance_W_m2};
}

function solve(input,cache) {
  const {wavelength_nm,substrate_n:g,background_n:host=1,panels:N=3,
    azimuth_nodes:M=12,sphere_gradient=false,feedback_steps:limit=sphere_gradient?24:12,feedback_rtol:tol=1e-7,
    quadrature_rtol=1e-5,sphere,cells,pitch_nm,origin_nm,polarization="x",sphere_feedback="point"}=input;
  const k=2*pi*host/wavelength_nm,m=g/host,R=(1-m)/(1+m);
  const stack=require("./focus_stack.cjs")(input,k,m);
  const jones=jonesVector(polarization);
  const {angle_deg=0,incident_azimuth_deg=0,incident_side="upper"}=input;
  if(typeof sphere_gradient!=="boolean"||(sphere_gradient&&(!sphere||!(k*sphere.radius_nm<=2))))
    throw Error("sphere_gradient requires a sphere with kR at most two");
  if(sphere_feedback!=="point"&&!(sphere_feedback==="uniform"&&sphere))
    throw Error("sphere_feedback must be point or uniform for a sphere");
  if (![wavelength_nm,host,g,tol,quadrature_rtol].every(positive)||m<1||m>4||
      !Number.isInteger(N)||N<1||N>8||!Number.isInteger(M)||M<6||M>48||
      !Number.isInteger(limit)||limit<0||limit>32||tol>=1||quadrature_rtol>=1||
      input.direction!==undefined||
      !["upper","substrate"].includes(incident_side)||
      !Number.isFinite(angle_deg)||angle_deg<0||angle_deg>=90||
      !Number.isFinite(incident_azimuth_deg)||Math.abs(incident_azimuth_deg)>360||
      (sphere!==undefined&&!(sphere?.center_nm?.[2]>sphere.radius_nm)))
    throw Error("invalid plane incidence, sphere clearance, substrate or numerical controls");
  const pupils=input.collections?.map(c=>aperture(c,host,g,jones));
  const pupil=input.collection===undefined?null:aperture(input.collection,host,g,jones);
  // voxeliter's free-space far integral is not a power diagnostic for
  // this boundary problem. Reintegrate all channels after feedback.
  const max_cells=input.max_cells===undefined?64:input.max_cells;
  if(!Number.isInteger(max_cells)||max_cells<1||max_cells>(sphere?64:256))
    throw Error("use max_cells from 1 to 256 for cubes, up to 64 for spheres");
  const request={sphere,cells,pitch_nm,origin_nm,wavelength_nm,background_n:host,
    max_cells,max_iterations:input.max_iterations??80,restart:input.restart??12,
    rtol:input.rtol??1e-10,polar_nodes:6,azimuth_nodes:12,balance_rtol:1};
  // Parallel transport the input Jones axes from normal incidence.
  const theta=angle_deg*pi/180,[a,b]=phase(incident_azimuth_deg*pi/180);
  const w=Math.cos(theta),q=Math.sin(theta),v=Math.hypot(w,Math.sqrt((m-1)*(m+1)));
  const rs=(w-v)/(w+v),rp=(m*m*w-v)/(m*m*w+v);
  const p=add(scale(jones[0],a),scale(jones[1],b));
  const s=sub(scale(jones[1],a),scale(jones[0],b));
  const lower=incident_side==="substrate";
  const direction=[q*a,q*b,lower?w:-w];
  const illumination={direction,angle_deg,incident_azimuth_deg,incident_side};
  const Q=m*q,V=m*w;
  const W=Q<=1?[m===1?w:Math.sqrt((1-Q)*(1+Q)),0]:[0,Math.sqrt((Q-1)*(Q+1))];
  const ts=divide([2*V,0],add([V,0],W));
  const tp=divide([2*m*V,0],add([V,0],scale(W,m*m)));
  if(lower) Object.assign(illumination,{ts,tp,kz_over_host_k:W,evanescent:Q>1});
  else Object.assign(illumination,{rs,rp});
  const focus=input.glass_pupil?require("./glasspupil.cjs").focus(input,jones,k,m):null;
  function drive([x,y,z]) {
    if (!(sphere||z>=pitch_nm/2)) throw Error("cubes cannot penetrate the interface");
    if(focus) return focus.drive([x,y,z]);
    if(lower) {
      // Equal incident irradiance: field in the denser medium is
      // 1/sqrt(m) of the equivalent host unit electric field.
      const lateral=k*Q*(a*x+b*y);
      if(!(Math.abs(lateral)+k*z*W[0]<1e7)) throw Error("unresolved illumination phase");
      const f=scale(phase(lateral+k*z*W[0]),Math.exp(-k*z*W[1])/Math.sqrt(m));
      const radial=mul(f,mul(tp,p)),tangential=mul(W,radial);
      const transverse=mul(f,mul(ts,s));
      return [sub(scale(tangential,a),scale(transverse,b)),
              add(scale(tangential,b),scale(transverse,a)),scale(radial,-Q)];
    }
    if(angle_deg) {
      const lateral=k*q*(a*x+b*y);
      if(!(Math.abs(lateral)+k*z*w<1e7)) throw Error("unresolved illumination phase");
      const incident=phase(lateral-k*z*w),back=phase(lateral+k*z*w);
      const tangential=scale(mul(p,sub(incident,scale(back,rp))),w);
      const normal=scale(mul(p,add(incident,scale(back,rp))),q);
      const transverse=mul(s,add(incident,scale(back,rs)));
      return [sub(scale(tangential,a),scale(transverse,b)),
              add(scale(tangential,b),scale(transverse,a)),normal];
    }
    const e=add(phase(-k*z),scale(phase(k*z),R));
    return [mul(e,jones[0]),mul(e,jones[1]),zero()];
  }
  const history=[];
  const shifts=input.center_shifts_nm;
  if(shifts!==undefined&&(!focus||sphere||!Array.isArray(shifts)||shifts.length!==cells.length||
      shifts.some(row=>!Array.isArray(row)||row.length!==3||!row.every(Number.isFinite))))
    throw Error("expected a displacement vector per focused site");
  let result=voxel.focus(request,drive,shifts);
  function failure() {
    return {status:result.status==="over_budget"?"over_budget":"inner_unresolved",
      inner_status:result.status,budget:result.budget,residual:result.residual,history};
  }
  if (result.status!=="converged") return failure();
  const sites=result.moments.map(x=>x.center_nm);
  const active=cache.active??=operator(sites,m,k,N,sphere,result.moments,
    sphere_feedback==="uniform",sphere_gradient,stack,max_cells>64);
  const external=sites.map(drive);
  const threshold=lower?tol*Math.max(...external.map(norm)):tol;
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
    if (step<=threshold||j===limit) break;
    result=voxel.focus(request,r=>{
      const index=lookup.get(r.join(','));
      return external[index].map((z,a)=>add(z,reflected[index][a]));
    },shifts);
    if (result.status!=="converged") return failure();
    previous=reflected;
  }
  const {absorption_nm2,moments}=result;
  const spectrum=angularSpectrum(moments,k);
  const budget=aliasBudget(moments,k,2*M),old=aliasBudget(moments,k,M);
  const coarse=radiate(spectrum,k,m,N,M,old,stack),fine=radiate(spectrum,k,m,2*N,2*M,budget,stack);
  const azimuth_error_nm2=budget.bounds;
  azimuth_error_nm2.scattering_nm2=Object.values(azimuth_error_nm2).reduce((s,x)=>s+x,0);
  if(!Number.isFinite(azimuth_error_nm2.scattering_nm2)) throw Error('nonfinite azimuth estimate');
  const polar_increment_nm2={};
  old.bounds.scattering_nm2=Object.values(old.bounds).reduce((s,x)=>s+x,0);
  for(const key of Object.keys(fine)) {
    const delta=fine[key]-coarse[key],error=azimuth_error_nm2[key]+old.bounds[key];
    if(!Number.isFinite(error)) throw Error("nonfinite combined azimuth estimate");
    polar_increment_nm2[key]=[delta-error,delta+error];
  }
  const angular_change=Math.max(...Object.keys(fine).map(key=>Math.abs(fine[key]-coarse[key])))/
    Math.max(Number.MIN_VALUE,fine.scattering_nm2);
  const balance_error_nm2=work_nm2-absorption_nm2-fine.scattering_nm2;
  const balance=Math.abs(balance_error_nm2)/Math.max(Number.MIN_VALUE,absorption_nm2+fine.scattering_nm2);
  const {green_change,distinct_pairs}=active;
  if (![work_nm2,balance,green_change,angular_change].every(Number.isFinite))
    throw Error("nonfinite interface solution");
  const status=focus&&Math.max(focus.diagnostics.radial_change,focus.diagnostics.azimuth_change)>quadrature_rtol?
    "illumination_unresolved":history.at(-1).step>threshold?"feedback_unresolved":
    (active.gradient?.after??0)>quadrature_rtol?"gradient_unresolved":
    Math.max(green_change,angular_change,active.consistency?.after??0)>quadrature_rtol?"quadrature_unresolved":
      balance>quadrature_rtol?"power_unresolved":"computed";
  const beam=focus?.flux(spectrum,sites[0],fine,absorption_nm2,work_nm2);
  if(beam) {
    const scale=input.glass_pupil.power_W;
    if(stack?.modes) beam.modes=stack.modes.map(mode=>({...mode,
      power_W:mode.area_nm2*scale*(k/(2*pi))**2}));
    const error=Math.max(beam.radial_change_W,beam.azimuth_change_W,
      -beam.reflected_W,-beam.transmitted_W,Math.abs(beam.empty_balance_W),
      Math.abs(beam.balance_error_W),Math.abs(beam.interference_error_W));
    beam.status=status!=="computed"?"source_unresolved":
      error>scale*quadrature_rtol?"flux_unresolved":"computed";
  }
  const evaluate=p=>collect(p,spectrum,k,m,N,M,fine.scattering_nm2,status,quadrature_rtol,sites,moments,stack);
  const collection=pupil?evaluate(pupil):null;
  const collections=pupils?.map(evaluate);
  function totalPort(c) {
    if(!c.receive) return null;
    const port=focus.receive(c,projector(c.analyzer),quadrature_rtol);
    if(beam.status!=="computed") port.status="source_unresolved";
    return port;
  }
  if(focus&&collection?.receive) beam.receive=totalPort(collection);
  if(focus&&collections) beam.receivers=collections.map(totalPort);
  const near=input.near_nm===undefined?undefined:beam?.status==="computed"?
    focusedNear(input,moments,active,k,m,jones,quadrature_rtol):{status:"source_unresolved"};
  return {status,...(near?{near}:{}),...(beam?{beam}:{}),jones,illumination:focus?.diagnostics??illumination,history,work_nm2,absorption_nm2,...fine,balance_error_nm2,
    diagnostics:{...result.diagnostics,sphere_feedback,consistency:active.consistency,gradient:active.gradient,
      packed_bytes:active.packed_bytes,grid_refinement_verified:false,azimuth_error_nm2,polar_increment_nm2,green_change,distinct_pairs,angular_change,balance,
      feedback_rtol:tol,feedback_threshold:threshold,quadrature_rtol,panels:2*N,azimuth_nodes:2*M},
    ...(sphere?{sphere:result.sphere}:{}),moments,
    ...(collections?{collections}:{}),...(collection?{collection}:{})};
};


function aperture(request,host,glass,[x,y]) {
  if (!request) throw Error("invalid collection");
  const [u,v]=mul(conj(x),y);
  const expected=[1,abs2(x)-abs2(y),2*u,2*v];
  const {side="substrate",na,inner_na=0,azimuth_deg=0,span_deg=360,
    analyzer,stokes=expected}=request;
  if (!["upper","substrate"].includes(side)||!positive(na)||na>(side==="upper"?host:glass)||
    !Number.isFinite(inner_na)||inner_na<0||inner_na>=na||!Number.isFinite(azimuth_deg)||
    Math.abs(azimuth_deg)>360||!positive(span_deg)||span_deg>360||
    !Array.isArray(stokes)||stokes.length!==4||stokes.some((v,j)=>!Number.isFinite(v)||Math.abs(v-expected[j])>1e-12)||
    (analyzer!==undefined&&(!Array.isArray(analyzer)||analyzer.length!==3||
      !analyzer.every(Number.isFinite)||Math.abs(Math.hypot(...analyzer)-1)>1e-14)))
    throw Error("invalid annulus, azimuth sector, analyzer or Stokes inconsistent with Jones drive");
  let receive;
  if(request.receive!==undefined) {
    const {source,irradiance_W_m2,reference_sqrt_W,phase_rad,origin_xy_nm=[0,0]}=request.receive??{};
    const pair=a=>Array.isArray(a)&&a.length===2&&a.every(Number.isFinite);
    if (!analyzer||typeof source!=="string"||!source.trim()||!positive(irradiance_W_m2)||
        !pair(reference_sqrt_W)||!pair(origin_xy_nm)||!Array.isArray(phase_rad)||
        !phase_rad.length||phase_rad.length>48||!phase_rad.every(Number.isFinite))
      throw Error("receive requires analyzer, source, irradiance, complex reference and 1–48 phases");
    receive={source,irradiance_W_m2,reference_sqrt_W,phase_rad,origin_xy_nm};
  }
  return {side,na,inner_na,azimuth_deg,span_deg,analyzer:analyzer??null,host,stokes,receive};
}

// Error per unit supremum of a harmonic envelope of degree d times
// exp(i t cos(phi-alpha)). Use exact periodic harmonics on a full turn
// and Chebyshev approximation on a sector with Gauss-Legendre nodes.
function angularError(t,d,count,span) {
  if(span===2*pi) {
    let error=4;
    for(let j=1;j<=count-d;j++) error*=t/(2*j);
    return Math.min(2,error);
  }
  let best=2;
  for(let j=1;j<=48;j++) {
    const beta=j/12,h=span*Math.sinh(beta)/2;
    if(h>30) break;
    const exponent=d*h+t*Math.sinh(h)-2*count*beta;
    if(exponent<0) best=Math.min(best,4*Math.exp(exponent)/(1-Math.exp(-beta)));
  }
  return best;
}

function projector(analyzer) {
  // Project electric amplitudes before squaring for nearly dark analyzers.
  let project;
  if (analyzer) {
    const [Q,A,B]=analyzer;
    const c=Math.sqrt((1+Math.abs(Q))/2);
    project=Q>=0?(x,y)=>add(scale(x,c),mul(y,[A/(2*c),-B/(2*c)])):
      (x,y)=>add(mul(x,[A/(2*c),B/(2*c)]),scale(y,c));
  }
  return project;
}
function collect(pupil,spectrum,k,m,N,M,total,sourceStatus,tol,sites,moments,stack) {
  const {host,receive,...config}=pupil;
  const {side,na,inner_na,azimuth_deg,span_deg,analyzer}=config;
  const top=side==="upper",lo=inner_na/host,hi=na/host;
  const U=Math.sqrt((m-1)*(m+1)),center=azimuth_deg*pi/180,span=span_deg*pi/180;
  const index=top?1:m;
  const stop=q=>Math.sqrt((index-q)*(index+q));
  const omega=span*(hi-lo)*(hi+lo)/(index*(stop(lo)+stop(hi)));
  const [dx,dy]=receive?receive.origin_xy_nm.map((t,j)=>t-sites[0][j]):[0,0];
  if (receive&&(!(omega>0)||sites.some(([x,y])=>
    k*hi*Math.hypot(receive.origin_xy_nm[0]-x,receive.origin_xy_nm[1]-y)>24)))
    throw Error("unresolved receive aperture or origin");
  const project=projector(analyzer);
  const diameter=Math.hypot(...[0,1].map(i=>{
    const v=sites.map(s=>s[i]);
    return Math.max(...v)-Math.min(...v);
  }));
  const weights=moments.map((v,i)=>[norm(v.moment_nm3),k*sites[i][2],
    receive?k*Math.hypot(sites[i][0]-receive.origin_xy_nm[0],sites[i][1]-receive.origin_xy_nm[1]):0]);
  const radius=Math.max(...weights.map(row=>row[2]));
  const bound={power_nm2:0};
  if(receive) bound.amplitude_nm=0;
  function render(panels,count,shift,estimate=false) {
    const angles=span_deg===360?
      array(count,j=>[...phase(center+span*(j+shift)/count),span/count]):
      voxel.quadrature(count).map(({mu,weight})=>[...phase(center+span*mu/2),span*weight/2]);
    const stokes_nm2=[0,0,0,0];
    let amplitude_nm=zero();
    let s_nm2=0,p_nm2=0,ordinary_nm2=0,supercritical_nm2=0,selected_nm2=0;
    function ring(w,v,q,W,evanescent) {
      let sFactor=top?[(w[0]-v)/(w[0]+v),0]:divide(scale(w,2),add(w,[v,0]));
      let pFactor=top?[(m*m*w[0]-v)/(m*m*w[0]+v),0]:divide(scale(w,2*m),add(scale(w,m*m),[v,0]));
      if(stack) {
        const f=stack.at(w,[v,0],q);
        sFactor=top?f.rs:f.ds;
        pFactor=top?f.rp:f.dp;
      }
      const radial=k**4*W*(top?1:v/(w[0]+w[1]));
      if(estimate) {
        const magnitudes=weights.map(([p,z])=>p*Math.exp(-w[1]*z));
        const scaleS=(top?1:0)+Math.sqrt(abs2(sFactor));
        const scaleP=((top?1:0)+Math.sqrt(abs2(pFactor)))*Math.sqrt(abs2(w)+q*q);
        const gain=Math.hypot(scaleS,scaleP);
        const envelope=gain*magnitudes.reduce((s,x)=>s+x,0);
        bound.power_nm2+=radial*span*envelope**2*angularError(k*q*diameter,4,count,span);
        if(receive) {
          const error=envelope*angularError(q*radius,2,count,span);
          bound.amplitude_nm+=error*k*k*W*span/Math.sqrt(index*omega);
        }
      }
      for (const [a,b,weight] of angles) {
        const {S,P,Su,Pu}=spectrum(w,q,a,b,top);
        const s=top?add(Su,mul(sFactor,S)):mul(sFactor,S);
        // Rotating to +z on the upper side reverses the radial p sign.
        const p=top?scale(add(Pu,mul(pFactor,P)),-1):mul(pFactor,P);
        const x=sub(scale(p,a),scale(s,b)),y=add(scale(p,b),scale(s,a));
        const W0=radial*weight,X=W0*abs2(x),Y=W0*abs2(y);
        const [u,vv]=mul(conj(x),y);
        stokes_nm2[0]+=X+Y; stokes_nm2[1]+=X-Y;
        stokes_nm2[2]+=2*W0*u; stokes_nm2[3]+=2*W0*vv;
        const field=project?project(x,y):null;
        selected_nm2+=project?W0*abs2(field):X+Y;
        if (receive) {
          // Flux amplitude per sqrt(sr) includes sqrt(m) v/w. The
          // solid-angle Jacobian cancels its modulus except 1/sqrt(m),
          // leaving |w|/w = -i for supercritical transmission.
          const offset=phase(k*q*(a*dx+b*dy));
          const f=mul(field,evanescent?mul(offset,[0,-1]):offset);
          amplitude_nm=add(amplitude_nm,scale(f,k*k*W*weight/Math.sqrt(index*omega)));
        }
        s_nm2+=W0*abs2(s); p_nm2+=W0*abs2(p);
        if (evanescent) supercritical_nm2+=X+Y;
        else ordinary_nm2+=X+Y;
      }
    }
    // In host w and u=Im(w), place endpoints at the physical stops.
    if (lo<1) {
      const end=Math.min(1,hi);
      const a=Math.sqrt((1-end)*(1+end)),b=Math.sqrt((1-lo)*(1+lo));
      const width=(end-lo)*(end+lo)/(a+b);
      integrate(width,panels,(t,W)=>{
        const w=a+t;
        ring([w,0],Math.hypot(w,U),Math.sqrt(Math.max(0,(1-w)*(1+w))),W,false);
      });
    }
    if (hi>1) {
      const start=Math.max(1,lo);
      const a=Math.sqrt((start-1)*(start+1)),b=Math.sqrt((hi-1)*(hi+1));
      const width=(hi-start)*(hi+start)/(a+b);
      integrate(pi/2,panels,(t,W)=>{
        const u=a+width*Math.sin(t)**2;
        ring([0,u],Math.sqrt(Math.max(0,(U-u)*(U+u))),Math.hypot(1,u),
          W*width*Math.sin(2*t),true);
      });
    }
    const collected_nm2=stokes_nm2[0];
    return {stokes_nm2,s_nm2,p_nm2,ordinary_nm2,supercritical_nm2,collected_nm2,selected_nm2,
      ...(receive?{amplitude_nm}:{})};
  }
  const fine=render(2*N,2*M,.5,true);
  if(receive) bound.balanced_W=2*Math.sqrt(abs2(receive.reference_sqrt_W))*
    Math.sqrt(receive.irradiance_W_m2)*1e-9*bound.amplitude_nm;
  if(!Object.values(bound).every(Number.isFinite)) throw Error("nonfinite angular bound");
  function change(row) {
    return Math.max(...fine.stokes_nm2.map((x,i)=>Math.abs(x-row.stokes_nm2[i])),
      ...["ordinary_nm2","supercritical_nm2","s_nm2","p_nm2","selected_nm2"]
        .map(key=>Math.abs(row[key]-fine[key])));
  }
  const radial=render(N,2*M,.5),azimuth=render(2*N,M,.125);
  const radial_nm2=change(radial),azimuth_nm2=change(azimuth);
  const relative=Math.max(radial_nm2,azimuth_nm2)/Math.max(fine.collected_nm2,Number.MIN_VALUE);
  if (!Number.isFinite(relative)) throw Error("nonfinite pupil response");
  const status=sourceStatus!=="computed"?"source_unresolved":
    relative>tol?"quadrature_unresolved":"computed";
  const {amplitude_nm,...powers}=fine;
  return {...config,...powers,status,fraction:total?fine.collected_nm2/total:null,
    ...(receive?{receive:balancePort(receive,status,omega,fine,radial,azimuth,tol)}:{}),
    diagnostics:{azimuth_bound:bound,radial_nm2,azimuth_nm2,relative,panels:2*N,azimuth_nodes:2*M}};
}


function balancePort(request,sourceStatus,solid_angle_sr,fine,radial,azimuth,tol) {
  const {irradiance_W_m2,reference_sqrt_W,phase_rad}=request;
  const {amplitude_nm,selected_nm2}=fine;
  const amplitudeChange=row=>Math.sqrt(abs2(sub(amplitude_nm,row.amplitude_nm)));
  const radial_nm=amplitudeChange(radial),azimuth_nm=amplitudeChange(azimuth);
  const error_nm=Math.max(radial_nm,azimuth_nm);
  const relative=error_nm/Math.max(Number.MIN_VALUE,Math.sqrt(selected_nm2));
  const signal_sqrt_W=scale(amplitude_nm,Math.sqrt(irradiance_W_m2)*1e-9);
  const signal_W=abs2(signal_sqrt_W),reference_W=abs2(reference_sqrt_W);
  const cross_W=mul(signal_sqrt_W,conj(reference_sqrt_W));
  const coupled_nm2=abs2(amplitude_nm);
  const efficiency=selected_nm2?coupled_nm2/selected_nm2:null;
  const fringe_change_W=2*Math.sqrt(reference_W)*error_nm*Math.sqrt(irradiance_W_m2)*1e-9;
  const frames=phase_rad.map(t=>{
    const r=mul(reference_sqrt_W,phase(t));
    const plus_W=abs2(add(signal_sqrt_W,r))/2,minus_W=abs2(sub(signal_sqrt_W,r))/2;
    const balanced_W=2*mul(cross_W,phase(-t))[0];
    return {phase_rad:t,plus_W,minus_W,balanced_W};
  });
  if (![relative,fringe_change_W,signal_W,reference_W,...cross_W,coupled_nm2,
      ...frames.flatMap(Object.values)].every(Number.isFinite)) throw Error("nonfinite port response");
  const status=sourceStatus!=="computed"?"source_unresolved":
    relative>tol||coupled_nm2>selected_nm2*(1+tol)?"quadrature_unresolved":"computed";
  return {...request,status,solid_angle_sr,amplitude_nm,coupled_nm2,efficiency,
    signal_sqrt_W,signal_W,reference_W,cross_W,frames,
    diagnostics:{radial_nm,azimuth_nm,relative,fringe_change_W}};
}


// Per-site Hermitian loss form. The scalar loss factor is common to
// both illuminations. Recover it implicitly from the diagonal powers,
// retaining complex phase in the normalized exciting-field overlap.
function basisCheck(input,cache,actual) {
  const basis=polarization=>solve({...input,polarization,
    collection:input.collection?.receive?{...input.collection,stokes:undefined}:undefined},cache);
  const X=basis("x"),Y=basis("y");
  const states=[X.status,Y.status];
  if (states.some(s=>s!=="computed")) return {status:"source_unresolved",states};
  const [a,b]=actual.jones,ab=mul(conj(a),b);
  let predicted_nm2=0,interference_nm2=0,l1_error_nm2=0;
  const matrices=actual.moments.map(({ijk,absorption_nm2},i)=>{
    const x=X.moments[i],y=Y.moments[i];
    const xx=x.absorption_nm2,yy=y.absorption_nm2;
    const nx=norm(x.exciting),ny=norm(y.exciting);
    let xy=zero();
    if (xx>0&&yy>0) {
      for(let j=0;j<3;j++) xy=add(xy,mul(conj(scale(x.exciting[j],1/nx)),scale(y.exciting[j],1/ny)));
      xy=scale(xy,Math.sqrt(xx)*Math.sqrt(yy));
    }
    const cross=2*mul(ab,xy)[0],value=abs2(a)*xx+abs2(b)*yy+cross;
    const error=value-absorption_nm2;
    predicted_nm2+=value;
    interference_nm2+=cross;
    l1_error_nm2+=Math.abs(error);
    return {ijk,xx_nm2:xx,yy_nm2:yy,xy_nm2:xy,interference_nm2:cross,
      predicted_nm2:value,error_nm2:error};
  });
  const relative=l1_error_nm2/Math.max(actual.absorption_nm2,Number.MIN_VALUE);
  if (![relative,interference_nm2,predicted_nm2].every(Number.isFinite))
    throw Error("nonfinite basis response");
  const tol=actual.diagnostics.quadrature_rtol;
  const result={status:relative<=tol?"computed":"basis_unresolved",states,
    matrices,predicted_nm2,interference_nm2,l1_error_nm2,relative};
  if (input.collection?.receive) {
    const ports=[X,Y,actual].map(s=>s.collection.receive);
    if(ports.some(p=>p.status!=="computed")) result.receive={status:"source_unresolved"};
    else {
      const [x,y,s]=ports.map(p=>p.amplitude_nm);
      const predicted_nm=add(mul(a,x),mul(b,y));
      const error_nm=Math.sqrt(abs2(sub(predicted_nm,s)));
      const bound=Math.sqrt(abs2(x)+abs2(y));
      result.receive={status:error_nm<=tol*bound?"computed":"basis_unresolved",
        x_nm:x,y_nm:y,predicted_nm,error_nm};
    }
  }
  return result;
}

function localHeat(input,actual) {
  const {source,irradiance_W_m2}=input.heat;
  const scaleW=irradiance_W_m2*1e-18;
  let integrated_W=0;
  const cells=actual.moments.map((row,i)=>{
    const center_m=(row.material_centroid_nm??row.center_nm).map(v=>v*1e-9);
    const volume_m3=(row.material_volume_nm3??input.pitch_nm**3)*1e-27;
    const power_W=row.absorption_nm2*scaleW,density_W_m3=power_W/volume_m3;
    if(!positive(volume_m3)||![...center_m,power_W,density_W_m3].every(Number.isFinite))
      throw Error("unresolved thermal cell");
    integrated_W+=density_W_m3*volume_m3;
    const terms=actual.basis?.status==="computed"?actual.basis.matrices[i]:null;
    return {ijk:row.ijk,center_m,volume_m3,power_W,density_W_m3,
      ...(terms?{interference_W:terms.interference_nm2*scaleW}:{})};
  });
  const power_W=actual.absorption_nm2*scaleW;
  if(![integrated_W,power_W].every(Number.isFinite)) throw Error("nonfinite heat");
  // Thermal deposition uses material centroids. The comparison at field
  // quadrature sites measures sensitivity only, never a replacement map.
  function centroid(point) {
    if(!power_W) return null;
    return array(3,j=>{
      const base=point(0)[j];
      return base+cells.reduce((s,c,i)=>s+(point(i)[j]-base)*(c.power_W/power_W),0);
    });
  }
  const centroid_m=centroid(i=>cells[i].center_m);
  const field_site_centroid_m=input.sphere?
    centroid(i=>actual.moments[i].center_nm.map(v=>v*1e-9)):undefined;
  return {status:"computed",source,irradiance_W_m2,cells,power_W,centroid_m,field_site_centroid_m,
    integrated_W,integration_error_W:integrated_W-power_W};
}

module.exports=function subvoxel(input) {
  if(input.collections!==undefined) {
    const list=input.collections;
    if(input.collection!==undefined||input.basis||
        !Array.isArray(list)||!list.length||list.length>16)
      throw Error("provide 1–16 collections without basis or collection");
    const intensities=new Set(list.filter(c=>c?.receive).map(c=>c.receive.irradiance_W_m2));
    if(input.heat) intensities.add(input.heat.irradiance_W_m2);
    if(intensities.size>1) throw Error("inconsistent irradiance across receivers and heat");
  }
  if(input.glass_pupil!==undefined) input=require("./glasspupil.cjs").prepare(input);
  const {basis=false,heat}=input;
  if(typeof basis!=="boolean") throw Error("expected boolean basis");
  if(heat!==undefined&&(!heat||typeof heat.source!=="string"||!heat.source.trim()||
      !positive(heat.irradiance_W_m2)||(input.collection?.receive&&
      input.collection.receive.irradiance_W_m2!==heat.irradiance_W_m2)))
    throw Error("heat requires source and consistent positive incident irradiance");
  const cache={},result=solve(input,cache);
  const ok=result.status==="computed";
  if(basis) result.basis=ok?basisCheck(input,cache,result):{status:"source_unresolved"};
  if(heat!==undefined) result.heat=ok?localHeat(input,result):{status:"source_unresolved"};
  return result;
};

// Use identical annulus and analyzer conventions for discrete orders.
module.exports.aperture=aperture;
module.exports.projector=projector;
