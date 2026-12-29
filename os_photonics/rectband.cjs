'use strict';
const rectbound=require('./rectbound.cjs');
const tau=2*Math.PI;
const sq=([x,y])=>x*x+y*y;
const dot=(a,b)=>a.reduce((s,v,i)=>s+v.Hx*b[i].Hx+v.Hy*b[i].Hy,0);
const overlap=(a,b)=>Math.abs(dot(a,b))/Math.sqrt(dot(a,a)*dot(b,b));
const sinc=x=>Math.abs(x)<1e-5?1-x*x/6:Math.sin(x)/x;

// Flat power per frequency. Integrate exp(i phi) exactly between
// endpoints under a piecewise linear unwrapped phase assumption.
function integrate(samples,input) {
  const [[a,b],[c,d]]=input.incident_sqrt_W;
  const px=a*a+b*b,py=c*c+d*d,total=px+py;
  let x=0,y=0,max_step_rad=0;
  for (let i=1;i<samples.length;i++) {
    const left=samples[i-1].relative_rad,right=samples[i].relative_rad;
    const weight=sinc((right-left)/2)/(samples.length-1);
    x+=weight*Math.cos((left+right)/2);
    y+=weight*Math.sin((left+right)/2);
    max_step_rad=Math.max(max_step_rad,Math.abs(right-left));
  }
  // C = <Ex* Ey> including the additional delay and analyzer phase.
  const u=a*c+b*d,v=a*d-b*c;
  const re=u*x-v*y,im=u*y+v*x;
  const modulation=Math.hypot(re,im);
  const plus_W=total/2+re,minus_W=total/2-re;
  if (!(Number.isFinite(modulation)&&modulation<=total*(0.5+1e-12)))
    throw new RangeError('unresolved polarization average');
  return {gamma:[x,y],coherence_W:[re,im],stokes_W:[total,px-py,2*re,2*im],
    visibility:2*modulation/total,degree_of_polarization:Math.hypot(px-py,2*re,2*im)/total,
    plus_W,minus_W,input_W:total,max_step_rad};
}

function sweep(input,degree,scale_nm,center) {
  const {intervals:N,length_nm:L,bandwidth_THz:B,delay_fs:delay,phase_rad:phase}=input;
  const samples=[];
  let previous=null,min_overlap=1;
  for (let i=0;i<=N;i++) {
    const frequency_THz=center+(i/N-0.5)*B;
    const wavelength_nm=299792.458/frequency_THz;
    const pair=['Ex','Ey'].map(polarization=>rectbound.trial(
      {...input,wavelength_nm,polarization},degree,scale_nm));
    if (pair.some(q=>q.status!=='bound_witness'))
      return {status:'missing_witness',frequency_THz,degree,scale_nm};
    const [x,y]=pair;
    if (previous) {
      const score=Math.min(...pair.map((q,j)=>overlap(previous[j].H_series_A_m,q.H_series_A_m)));
      min_overlap=Math.min(min_overlap,score);
      if (!(min_overlap>=0.99))
        return {status:'untracked',frequency_THz,degree,scale_nm,min_overlap};
    }
    previous=pair;
    const delta_rad=tau*L*(x.n_eff-y.n_eff)/wavelength_nm;
    const relative_rad=phase+tau*frequency_THz*delay*1e-3-delta_rad;
    if (!(Math.max(Math.abs(relative_rad),Math.abs(delta_rad))<1e10))
      throw new RangeError('unresolved differential phase');
    samples.push({...(input.interface_check?{Ex_witness:x.witness_n_eff,Ey_witness:y.witness_n_eff}:{}),
      frequency_THz,wavelength_nm,Ex_n_eff:x.n_eff,Ey_n_eff:y.n_eff,delta_rad,relative_rad});
  }
  return {status:'tracked',samples,min_overlap,degree,scale_nm,...integrate(samples,input)};
}

module.exports=function rectband(p) {
  const {intervals:N=4,length_nm:L,bandwidth_THz:B,incident_sqrt_W:a,delay_fs=0,phase_rad=0}=p;
  const center=299792.458/p.wavelength_nm;
  if (!Number.isInteger(N)||N<4||N>16||N%2||!Number.isFinite(B)||!(B>=center*1e-10&&B<=0.25*center)||
      ![phase_rad,delay_fs,L].every(Number.isFinite)||L<0||!Array.isArray(a)||a.length!==2||
      !a.every(z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite))||
      !(sq(a[0])+sq(a[1])>0)||!Number.isFinite(sq(a[0])+sq(a[1])))
    throw new RangeError('need even 4..16 intervals, bandwidth/carrier in [1e-10,0.25], length nm and two modal power waves');
  if (p.interface_check!==undefined && typeof p.interface_check!=='boolean')
    throw new RangeError('interface_check must be boolean');
  const input={...p,delay_fs,phase_rad,intervals:N};
  // Validate the physical guide and freeze its center-frequency scales.
  const ref=rectbound({...input,polarization:'Ex'});
  const scale=ref.fine.scale_nm,D=ref.fine.degree;
  const info={method:'flat-frequency-open-modal-band',center_THz:center,bandwidth_THz:B,
    wavelength_nm:p.wavelength_nm,n_core:p.n_core,n_clad:p.n_clad,core_nm:p.core_nm,
    incident_sqrt_W:a,intervals:N,length_nm:L,delay_fs,phase_rad};
  const fine=sweep(input,D,scale,center);
  if (fine.status!=='tracked') return {...info,status:fine.status,fine};
  function comparison(v) {
    if (v.status!=='tracked') return v;
    return {status:v.status,delta_visibility:fine.visibility-v.visibility,
      delta_plus_W:fine.plus_W-v.plus_W,
      gamma_error:Math.hypot(...fine.gamma.map((x,i)=>x-v.gamma[i]))};
  }
  const coarse=integrate(fine.samples.filter((_,i)=>i%2===0),input);
  let max_midpoint_error_rad=0;
  for (let i=1;i<N;i+=2) {
    const a=fine.samples;
    max_midpoint_error_rad=Math.max(max_midpoint_error_rad,
      Math.abs(a[i].delta_rad-(a[i-1].delta_rad+a[i+1].delta_rad)/2));
  }
  // Least-squares group-delay compensation of the propagation phase.
  // Fit unwrapped phase, then rotate the residual coherence for maximum
  // power in the plus analyzer. Suppress phase settings at a null.
  const mean=fine.samples.reduce((s,q)=>s+q.delta_rad,0)/(N+1);
  let num=0,den=0;
  for (let i=0;i<=N;i++) {
    const omega=tau*(i/N-0.5)*B*1e-3;
    num+=omega*(fine.samples[i].delta_rad-mean);
    den+=omega*omega;
  }
  const fit=num/den;
  const corrected=fine.samples.map(q=>({...q,relative_rad:tau*q.frequency_THz*fit*1e-3-q.delta_rad}));
  const compensated=integrate(corrected,input);
  const [x,y]=compensated.coherence_W;
  const compensation={delay_fs:fit,phase_rad:compensated.visibility>1e-10?-Math.atan2(y,x):null,
    visibility:compensated.visibility,peak_plus_W:compensated.input_W/2+Math.hypot(x,y)};
  const basis=comparison(sweep(input,D-2,scale,center));
  const shifted=comparison(sweep(input,D,ref.shifted.scale_nm,center));
  const independent=p.interface_check?require('./rectbasis.cjs')(input,fine.samples,integrate):undefined;
  return {...info,...(independent?{interface_check:independent}:{}),status:'tracked',fine,max_midpoint_error_rad,compensation,
    frequency:comparison({...coarse,status:'tracked'}),basis,shifted};
};
