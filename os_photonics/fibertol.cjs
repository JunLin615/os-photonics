'use strict';

const fiber=require('./fiber.cjs');
const positive=x=>Number.isFinite(x) && x>0;
const vector=x=>Array.isArray(x) && x.length===2 && x.every(Number.isFinite);
const pi=Math.PI;

module.exports=function fibertol(input) {
  const {wavelength_nm,waist_nm:w,n=1,offset_nm:offset=[0,0],tilt_xy:tilt=[0,0],
    defocus_nm:z=0,quadrature_tolerance:tol=1e-5,relative_loss:loss=0.01,radial_panels:N=256,azimuths:M=64,
    receiver='LP01',receiver_waist_nm:g}=input;
  if (![wavelength_nm,w,n,loss,tol].every(positive) || loss>0.1 ||
      !vector(offset) || !vector(tilt) || !Number.isFinite(z) ||
      !Number.isInteger(N) || N<32 || N>2048 || N%4 ||
      !Number.isInteger(M) || M<16 || M>512 || M%4 ||
      !['LP01','gaussian'].includes(receiver) ||
      (receiver==='gaussian' ? !positive(g) : g!==undefined))
    throw new RangeError('need a supported receiver, finite launch geometry and valid integration sizes');
  const k=2*pi*n/wavelength_nm, zr=k*w*w/2, div=2/(k*w);
  const a=receiver==='gaussian' ? g : input.radius_nm;
  if (!positive(a) || !positive(zr) || !(div<=0.25 && Math.hypot(...tilt)<=0.2) ||
      !(w/a>=0.2 && w/a<=20)) throw new RangeError('unsupported paraxial angle, radius or waist ratio');
  const center=offset.map((v,i)=>v+z*tilt[i]);
  // Cover both the nominal launch and local single-axis checks.
  const distance=Math.hypot(...center), width=w*Math.hypot(1,z/zr);
  const end=Math.max(2*a,8*w,distance+6*width);
  if (!positive(end)) throw new RangeError('unresolved launch extent');
  const span=Math.log(end/a);
  const radii=[],jac=[];
  for (let j=0;j<=N;++j) {
    radii.push(a*j/N);
    jac.push(a);
  }
  for (let j=0;j<=N;++j) {
    const r=a*Math.exp(span*j/N);
    radii.push(r);
    jac.push(r*span);
  }
  let profile, mode=null;
  if (receiver==='LP01') {
    const f=fiber({...input,radii_nm:radii});
    if (f.status!=='solved') return {status:f.status,reason:f.reason,V:f.V};
    profile=f.field_sqrtW_per_nm;
    mode={n_eff:f.n_eff,V:f.V,single_mode:f.single_mode,
      aligned_fraction:f.gaussian_power_fraction,diagnostics:f.diagnostics};
  } else profile=radii.map(r=>Math.sqrt(2/pi)/g*Math.exp(-((r/g)**2)));

  function integrate(stride,position,t,dz,aligned=false) {
    const m=M/stride, u=dz/zr, W=w*Math.hypot(1,u);
    const alpha=Math.atan(u)+k*dz*(t[0]**2+t[1]**2)/2;
    const at=position.map((v,i)=>v+dz*t[i]);
    const rays=Array.from({length:m},(_,j)=>[Math.cos(2*pi*j/m),Math.sin(2*pi*j/m)]);
    let real=0,imag=0,P=0,Q=0,first=0,second=0;
    for (let region=0;region<2;region++) for (let j=0;j<=N;j+=stride) {
      const i=region*(N+1)+j,r=radii[i],L=profile[i];
      const area=2*pi*r*jac[i]*stride/(3*N)*(j===0||j===N?1:(j/stride)%2?4:2);
      Q+=area*L*L;
      if (aligned) {
        const rho=(r/w)**2;
        const value=area*L*Math.sqrt(2/pi)/w*Math.exp(-rho);
        real+=value;
        first+=rho*value;
        second+=rho*rho*value;
        continue;
      }
      for (const [cx,cy] of rays) {
        const x=r*cx,y=r*cy;
        const rho=((x-at[0])/W)**2+((y-at[1])/W)**2;
        if (rho>80) continue;
        const amp=Math.sqrt(2/pi)/W*Math.exp(-rho);
        const phase=k*(x*t[0]+y*t[1])+rho*u-alpha;
        const factor=area*amp*L/m;
        real+=factor*Math.cos(phase);
        imag+=factor*Math.sin(phase);
        P+=area*amp*amp/m;
      }
    }
    return {amplitude:[real,imag],power_fraction:real*real+imag*imag,
      beam_power:P,receiver_power:Q,first,second};
  }
  const zero=[0,0];
  const ref=integrate(1,zero,zero,0,true), C=ref.amplitude[0];
  if (!positive(C)) throw new RangeError('unresolved aligned overlap');
  // Radial moments of the real amplitude product at alignment.
  const mu=ref.first/C, nu=ref.second/C;
  const curvatures={
    offset_nm:2*(1-mu)/(w*w),
    tilt_xy:mu*(k*w)**2/2,
    defocus_nm:(1-2*mu+nu-mu*mu)/(zr*zr)
  };
  const tolerances={};
  const trialErrors=[];
  for (const [key,coefficient] of Object.entries(curvatures)) {
    const value=Math.sqrt(loss/coefficient);
    if (!positive(coefficient) || !positive(value) || (key==='tilt_xy' && value>0.2) ||
        (key==='offset_nm' && value+5*w>end) ||
        (key==='defocus_nm' && 5*w*Math.hypot(1,value/zr)>end)) {
      tolerances[key]={coefficient,status:'outside_local_check',estimate:null};
      continue;
    }
    const trial=integrate(1,key==='offset_nm'?[value,0]:zero,
      key==='tilt_xy'?[value,0]:zero,key==='defocus_nm'?value:0);
    trialErrors.push(Math.abs(1-trial.beam_power));
    tolerances[key]={coefficient,status:'quadratic_estimate',estimate:value,
      direct_relative_loss:1-trial.power_fraction/ref.power_fraction};
  }
  const result=integrate(1,offset,tilt,z), coarse=integrate(2,offset,tilt,z);
  const error=Math.hypot(...result.amplitude.map((x,i)=>x-coarse.amplitude[i]));
  const beam_tail_bound=Math.exp(-(((end-distance)/width)**2));
  const mismatch=mode===null ? null : ref.power_fraction-mode.aligned_fraction;
  if (![result.power_fraction,ref.power_fraction,result.beam_power,result.receiver_power,error,
        ...Object.values(curvatures)].every(Number.isFinite)) throw new RangeError('unresolved quadrature');
  const coarseRef=integrate(2,zero,zero,0,true);
  const aligned_delta=Math.abs(coarseRef.power_fraction-ref.power_fraction);
  const max_error=Math.max(...trialErrors,Math.abs(1-result.beam_power),error,aligned_delta,
    Math.abs(mismatch??0),Math.max(0,result.receiver_power-1));
  const diagnostics={radial_panels:N,azimuths:M,radius_nm:end,beam_window_power:result.beam_power,
      receiver_window_power:result.receiver_power,tail_amplitude_bound:beam_tail_bound,
      coarsening_amplitude_delta:error,radial_reference_delta:mismatch,aligned_delta,max_error,
      quadrature_tolerance:tol};
  if (!(max_error<=tol)) return {status:'unresolved',reason:'quadrature',diagnostics};
  return {method:'paraxial-gaussian-alignment',status:'solved',receiver,mode,
    wavelength_nm,n,waist_nm:w,rayleigh_nm:zr,divergence_rad:div,offset_nm:offset,
    tilt_xy:tilt,defocus_nm:z,beam_center_nm:center,beam_radius_nm:width,
    amplitude:result.amplitude,power_fraction:result.power_fraction,
    aligned_fraction:ref.power_fraction,relative_loss:loss,tolerances,
    diagnostics};
};
