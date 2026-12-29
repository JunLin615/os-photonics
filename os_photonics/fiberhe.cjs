'use strict';
const {indexAt}=require('./materials.cjs');
const pi=Math.PI,Z0=376.730313668;
const positive=x=>Number.isFinite(x)&&x>0;
const first=2.404825557695773;

// Angular integral of J0 and minus its derivative. The modified
// Bessel pair uses the decaying hyperbolic integral with a finite tail.
function J(x,N) {
  let a=0,b=0;
  for (let i=0;i<N;i++) {
    const c=Math.cos(pi*(i+0.5)/N);
    a+=Math.cos(x*c);b+=c*Math.sin(x*c);
  }
  return [a/N,b/N];
}
function K(x,N) {
  const h=Math.acosh(1+48/x)/N;
  let a=0,b=0;
  for (let i=0;i<N;i++) {
    const c=Math.cosh(h*(i+0.5)),e=Math.exp(-x*c);
    a+=e;b+=c*e;
  }
  return [a*h,b*h];
}

function solve(k,n,m,N) {
  const V=k*Math.sqrt((n-m)*(n+m));
  if (!(V>=0.8 && V<=5)) throw new RangeError('HE11 implementation requires 0.8 <= V <= 5');
  // F(1)=1 in both media, Ez ~ F cos(phi), Z0 Hz ~ d F sin(phi).
  // Eliminate d, subtract the common n_eff² term before dividing by
  // the confinement b=w²/V². Use log(w/u) for weakly bound modes.
  function at(t) {
    const ratio=Math.exp(t),u=V/Math.hypot(1,ratio),w=u*ratio;
    const b=(w/V)**2,n2=m*m+b*(n-m)*(n+m);
    const [j0,j1]=J(u,N),[k0,k1]=K(w,N);
    const x=u*j0/j1,y=-w*k0/k1;
    const p=x+y/(ratio*ratio),q=n*n*x+m*m*y/(ratio*ratio);
    const residual=q+n2*p-b*p*q;
    const ne=Math.sqrt(n2),d=ne/(1-b*p);
    return {u,w,V,b,ne,d,j1,k1,residual};
  }
  let lo=V>first?Math.log(Math.sqrt((V-first)*(V+first))/first):-15;
  let hi=Math.log(6);
  if (!(at(lo).residual<0 && at(hi).residual>0))
    throw new RangeError('unresolved HE11 confinement');
  for (let i=0;i<60;i++) {
    const t=(lo+hi)/2;
    if (at(t).residual>0) hi=t;
    else lo=t;
  }
  const root=at((lo+hi)/2);
  if (!(Math.abs(root.residual)<1e-9 && root.w>1e-5 && root.ne>m))
    throw new RangeError('unresolved HE11 root or cladding tail');
  return root;
}

function profile(root,k,n,m,r,inside) {
  const {u,w,j1,k1,d,ne}=root;
  let f,g,s;
  if (inside) {
    const [a,b]=J(u*r,32);
    f=b/j1;g=u*a/j1;s=u*u;
  } else {
    if (w*r>700) return [0,0,0,0,0,0];
    const [a,b]=K(w*r,96);
    f=b/k1;g=-w*a/k1;s=-w*w;
  }
  const z=r===0?u/(2*j1):f/r,df=g-z,e=inside?n*n:m*m;
  // Real Er, Ephi, Z0 Hr, Z0 Hphi, imaginary Ez, Z0 Hz.
  // Angular factors are respectively cos,sin,sin,cos,cos,sin.
  return [k*(ne*df+d*z)/s,-k*(ne*z+d*df)/s,
    k*(ne*d*df+e*z)/s,k*(ne*d*z+e*df)/s,-f,-d*f];
}

function integrate(root,k,n,m,N) {
  const span=Math.log1p(28/root.w);
  let core=0,clad=0,coreE=0,electric=0,magnetic=0,longitudinal=0;
  function add(r,weight,inside) {
    const [a,b,c,d,e,f]=profile(root,k,n,m,r,inside);
    const eps=inside?n*n:m*m,p=weight*r;
    if (inside) core+=p*(a*d-b*c);
    else clad+=p*(a*d-b*c);
    if (inside) coreE+=p*eps*(a*a+b*b+e*e);
    electric+=p*eps*(a*a+b*b+e*e);
    magnetic+=p*(c*c+d*d+f*f);
    longitudinal+=p*eps*e*e;
  }
  for (let i=0;i<=N;i++) {
    const t=i/N,v=(i===0||i===N?1:i%2?4:2)/(3*N);
    add(t,v,true);
    const r=Math.exp(span*t);
    add(r,v*r*span,false);
  }
  const flux=core+clad;
  if (!positive(flux)) throw new RangeError('unresolved axial power');
  return {flux,coreE,cladE:electric-coreE,core_power_fraction:core/flux,longitudinal_electric_fraction:longitudinal/electric,
    energy_group_index:(electric+magnetic)/(2*flux),energy_mismatch:(electric-magnetic)/(electric+magnetic)};
}

module.exports=function fiberhe(input) {
  const {wavelength_nm:lambda,radius_nm:a,n_core,n_clad,points_nm=[],panels:N=512,
    polarization_rad:angle=0,frequency_step:h=0.0002}=input;
  if (![lambda,a,h].every(positive)||h<1e-6||h>0.01||!Number.isFinite(angle)||
      !Array.isArray(points_nm)||points_nm.length>16384||
      !points_nm.every(v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite))||
      !Number.isInteger(N)||N<64||N>4096||N%4)
    throw new RangeError('need positive nm dimensions, [x,y] points, 64..4096 panels divisible by 4, step 1e-6..0.01');
  const k=2*pi*a/lambda;
  function indices(x) {
    const [n,e]=indexAt(n_core,lambda/x),[m,f]=indexAt(n_clad,lambda/x);
    if (!(n>m && e===0 && f===0)) throw new RangeError('need lossless core index above cladding');
    return [n,m];
  }
  const [n,m]=indices(1);
  const root=solve(k,n,m,96),coarse=solve(k,n,m,48);
  const fine=integrate(root,k,n,m,N),half=integrate(root,k,n,m,N/2);
  const amplitude=1/Math.sqrt(pi*(a*1e-9)**2*fine.flux/(2*Z0));
  if (!positive(amplitude)) throw new RangeError('unresolved field normalization');
  const fields=points_nm.map(([x,y])=>{
    const r=Math.hypot(x,y)/a,t=Math.atan2(y,x);
    const [er,ep,hr,hp,ez,hz]=profile(root,k,n,m,r,r<=1);
    const c=Math.cos(t-angle),s=Math.sin(t-angle);
    function xyz(u,v,z,scale) {
      return [[scale*(u*Math.cos(t)-v*Math.sin(t)),0],
        [scale*(u*Math.sin(t)+v*Math.cos(t)),0],[0,scale*z]];
    }
    return {point_nm:[x,y],E_V_m:xyz(er*c,ep*s,ez*c,amplitude),
      H_A_m:xyz(hr*s,hp*c,hz*s,amplitude/Z0)};
  });
  // Check four tangential traces, normal displacement and magnetic flux.
  const trace=inside=>{
    const t=profile(root,k,n,m,1,inside);
    t[0]*=(inside?n:m)**2;
    return t;
  };
  // Boundary values for azimuthal orders 0 and 2 and logarithmic
  // slopes for the exact Hankel integrals used by fiberport.
  function harmonic(inside) {
    const [er,ep,hr,hp]=profile(root,k,n,m,1,inside);
    const q=inside?root.u:root.w;
    const [a,b]=inside?J(q,96):K(q,96);
    const slope=[-q*b/a,inside?q*b/(2*b/q-a)-2:-q*b/(2*b/q+a)-2];
    return {E_V_m:[er-ep,er+ep].map(x=>x*amplitude/2),
      H_A_m:[hp+hr,hp-hr].map(x=>x*amplitude/(2*Z0)),slope};
  }
  const left=trace(true),right=trace(false);
  const jump=Math.max(...left.map((v,i)=>Math.abs(v-right[i])/Math.max(1,Math.abs(v),Math.abs(right[i]))));
  if (!(jump<1e-7)) throw new RangeError('unresolved vector interface');
  function derivative(step) {
    const [u,v]=indices(1+step),[x,y]=indices(1-step);
    const high=solve(k*(1+step),u,v,96),low=solve(k*(1-step),x,y,96);
    const slope=((1+step)*high.ne-(1-step)*low.ne)/(2*step);
    const correction=((u-x)*fine.coreE/n+(v-y)*fine.cladE/m)/(2*step*fine.flux);
    return {slope,energy:fine.energy_group_index+correction,correction};
  }
  let dispersion;
  const knot=[n_core,n_clad].some(p=>p?.samples?.some(([w])=>w>=lambda/(1+h)&&w<=lambda/(1-h)));
  if (knot) dispersion={status:'material_knot_or_edge'};
  else {
    try {
      const d=derivative(h/2),e=derivative(h);
      dispersion={status:'computed',group_index:d.slope,energy_group_index:d.energy,
        material_correction:d.correction,slope_minus_energy:d.slope-d.energy,
        step_delta:d.slope-e.slope,delay_ps_per_m:1e12*d.slope/299792458};
    } catch (err) {
      if (!(err instanceof RangeError)) throw err;
      dispersion={status:'unresolved_stencil',reason:err.message};
    }
  }
  return {method:'circular-step-index-HE11',wavelength_nm:lambda,radius_nm:a,n_core:n,n_clad:m,
    material_inputs:{n_core,n_clad},V:root.V,u:root.u,w:root.w,b:root.b,
    n_eff:root.ne,beta_rad_per_nm:2*pi*root.ne/lambda,decay_length_nm:a/root.w,
    below_first_higher_cutoff:root.V<first,polarization_rad:angle,power_W:1,
    core_power_fraction:fine.core_power_fraction,longitudinal_electric_fraction:fine.longitudinal_electric_fraction,
    harmonics_at_radius:{core:harmonic(true),clad:harmonic(false)},
    fields,dispersion,diagnostics:{frequency_step:h,panels:N,interface_jump:jump,
      frozen_energy_group_index:fine.energy_group_index,energy_mismatch:fine.energy_mismatch,
      determinant_residual:root.residual,root_delta_u:root.u-coarse.u,
      core_fraction_delta:fine.core_power_fraction-half.core_power_fraction,
      flux_relative_delta:1-half.flux/fine.flux}};
};
