'use strict';
const {indexAt}=require('./materials.cjs');
const pi=Math.PI,Z0=376.730313668,j=2.404825557695773;
const positive=x=>Number.isFinite(x)&&x>0;

function J(x) {
  let a=1,b=x/2,j0=a,j1=b;
  for (let i=1;i<24;i++) {
    a*=-x*x/(4*i*i);
    b*=-x*x/(4*i*(i+1));
    j0+=a;j1+=b;
  }
  return [j0,j1];
}
function K(x,N) {
  if (x>700) return [0,0];
  const h=Math.acosh(1+50/x)/N;
  let a=0,b=0;
  for (let i=0;i<N;i++) {
    const c=Math.cosh(h*(i+0.5)),e=Math.exp(-x*c);
    a+=e;b+=c*e;
  }
  return [h*a,h*b];
}

// G = E_phi (TE) or Z0 H_phi (TM). Continuity of the longitudinal
// component matches (G'+G/r)/epsilon for TM and G'+G/r for TE.
function solve(V,A,N) {
  const D=(V-j)*(V+j);
  function at(t) {
    const w=Math.sqrt(D*t),u=Math.sqrt(j*j+D*(1-t));
    const du=D*(1-t)/(u+j);
    const [j0,j1]=J(u),[k0,k1]=K(w,N);
    // Expand u J0 / J1 at its zero to avoid cancellation.
    const P=du<1e-6?-du*(j+1.5*du):u*j0/j1;
    const Q=w*k0/k1;
    return {u,w,j1,k1,P,Q,residual:(P+A*Q)/D};
  }
  let lo=0,hi=1;
  // u must stay below the first J1 zero, 3.83170597...
  const limit=3.8317059;
  if (V>limit) lo=(V-limit)*(V+limit)/D;
  if (lo>0 && !(at(lo).residual<0)) throw new RangeError('root beyond search interval');
  for (let i=0;i<70;i++) {
    const t=(lo+hi)/2;
    if (at(t).residual>0) hi=t;
    else lo=t;
  }
  const root=at((lo+hi)/2);
  if (!(Math.abs(root.residual)<1e-9)) throw new RangeError('unresolved boundary residual');
  return root;
}

module.exports=function fiberhigher(input) {
  const {wavelength_nm:lambda,radius_nm:a,n_core,n_clad,points_nm=[]}=input;
  if (![lambda,a].every(positive)||!Array.isArray(points_nm)||points_nm.length>16384||
      !points_nm.every(p=>Array.isArray(p)&&p.length===2&&p.every(Number.isFinite)))
    throw new RangeError('need positive nm dimensions and [x,y] sample points');
  const [n,e]=indexAt(n_core,lambda),[m,f]=indexAt(n_clad,lambda);
  if (!(n>m&&e===0&&f===0)) throw new RangeError('need lossless core above cladding');
  const k=2*pi*a/lambda,contrast=(n-m)*(n+m),V=k*Math.sqrt(contrast);
  if (!positive(V)||V>5||!positive(a*a*1e-18)) throw new RangeError('require 0 < V <= 5 and resolved area');
  const margin=V-j;
  const info={method:'circular-step-index-TE01-TM01',wavelength_nm:lambda,radius_nm:a,
    material_inputs:{n_core,n_clad},n_core:n,n_clad:m,V,cutoff_V:j,margin_V:margin,
    cutoff_radius_nm:a*(j/V)};
  if (!positive(info.cutoff_radius_nm)) throw new RangeError('unresolved cutoff radius');
  if (Math.abs(margin)<=1e-12)
    return {...info,status:'cutoff_band',single_mode:null,modes:[]};
  if (margin<0) return {...info,status:'below_cutoff',single_mode:true,modes:[]};

  function mode(name) {
    const tm=name==='TM01',core=tm?n*n:1,clad=tm?m*m:1;
    const root=solve(V,core/clad,192),half=solve(V,core/clad,96);
    const {u,w,j1,k1,P,Q,residual}=root;
    const b=(w/V)**2,ne=Math.sqrt(m*m+b*contrast),gap=b*contrast/(ne+m);
    // Lommel integrals of the squared azimuthal field with G(a)=1.
    const inside=(1-P*(2-P)/(u*u))/(2*core);
    const outside=(Q*(Q+2)/(w*w)-1)/(2*clad);
    const scale=Math.sqrt(Z0/(pi*(a*1e-9)**2*ne*(inside+outside)));
    const beta=2*pi*ne/lambda;
    if (![inside,outside,scale,gap,beta,a/w].every(positive))
      throw new RangeError('unresolved power, index gap or decay length');
    const fields=points_nm.map(point_nm=>{
      const [x,y]=point_nm,r=Math.hypot(x,y)/a,phi=Math.atan2(y,x);
      const c=Math.cos(phi),s=Math.sin(phi),inner=r<=1;
      const [v,g]=inner?J(u*r):K(w*r,192);
      const G=scale*g/(inner?j1:k1);
      const L=scale*(inner?u*v/j1:-w*v/k1)/(k*(inner?core:clad));
      const R=ne*G/(inner?core:clad);
      const E=tm?[R*c,R*s,L]:[-G*s,G*c,0];
      const H=tm?[-G*s,G*c,0]:[-R*c,-R*s,-L];
      if (![...E,...H].every(Number.isFinite)) throw new RangeError('unresolved fields');
      const xyz=([x,y,z])=>[[x,0],[y,0],[0,z]];
      return {point_nm,E_V_m:xyz(E),H_A_m:xyz(H.map(v=>v/Z0))};
    });
    return {name,u,w,b,n_eff:ne,index_gap:gap,beta_rad_per_nm:beta,decay_length_nm:a/w,
      power_W:1,core_power_fraction:inside/(inside+outside),fields,
      diagnostics:{scaled_interface_residual:residual,relative_w_change:1-half.w/w,
        index_gap_rounded_away:ne===m}};
  }
  return {...info,status:'higher_modes_guided',single_mode:false,modes:['TE01','TM01'].map(mode)};
};
