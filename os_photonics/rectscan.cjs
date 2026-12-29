'use strict';
const rectopen=require('./rectopen.cjs');
const tau=2*Math.PI;
const add=([x,y],[a,b])=>[x+a,y+b];
const sub=([x,y],[a,b])=>[x-a,y-b];
const mul=([x,y],[a,b])=>[x*a-y*b,x*b+y*a];
const phase=t=>[Math.cos(t),Math.sin(t)];
const mag=z=>Math.hypot(...z);

// Exact average of the linear complex envelope times exp(i linear phase).
// For x in [-1,1], mean x exp(i t x) = -i sinc'(t).
function moment(a,b,p,q) {
  const t=(q-p)/2;
  const s=Math.abs(t)<1e-4?1-t*t/6:Math.sin(t)/t;
  const d=Math.abs(t)<1e-4?t*(1/3-t*t/30):(s-Math.cos(t))/t;
  return mul(phase((p+q)/2),add(mul(add(a,b),[s/2,0]),mul(sub(b,a),[0,d/2])));
}

function observe(nodes,key,reference,delay) {
  const N=nodes.length-1;
  const angle=q=>q[key].lead_rad-tau*q.frequency_THz*delay*1e-3;
  let integral=[0,0],signal_W=0;
  for (let j=1;j<=N;j++) {
    const u=nodes[j-1],v=nodes[j],a=u[key].amplitude,b=v[key].amplitude;
    signal_W+=(mag(add(a,b))**2/4+mag(sub(b,a))**2/12)/N;
    integral=add(integral,moment(a,b,angle(u),angle(v)));
  }
  const reference_W=mag(reference)**2;
  const cross=mul(integral,[reference[0]/N,-reference[1]/N]);
  const total=signal_W+reference_W;
  if (!(Number.isFinite(total)&&mag(cross)<=total*(0.5+1e-10)))
    throw new RangeError('unresolved spectral power');
  return {signal_W,reference_W,cross_W:cross,plus_W:total/2+cross[0],minus_W:total/2-cross[0],
    balanced_W:2*cross[0],visibility:2*mag(cross)/total};
}

function sample(input,frequency_THz) {
  const {lead_nm:D,plane_shift_nm:z}=input;
  const wavelength_nm=299792.458/frequency_THz;
  const result=rectopen({...input,wavelength_nm});
  const q=result.roundtrip,A=q.full.amplitude_sqrt_W;
  const beta=tau*q.port.n_eff/wavelength_nm;
  // The instrument wave travels towards -z. A positive shift here
  // advances along propagation. The detector stays at physical D.
  const wave=mul(A,phase(z*beta));
  const detector=mul(wave,phase((D-z)*beta));
  const recovered=mul(wave,phase(-z*beta));
  const error=mag(sub(detector,mul(A,phase(D*beta))))/Math.sqrt(result.receive_mode.incident_W);
  if (!(beta*D<1e9 && error<1e-7)) throw new RangeError('unresolved port reference');
  return {frequency_THz,wavelength_nm,incident_W:result.receive_mode.incident_W,
    reciprocity_error:q.reciprocity_error_normalized,reference_error:error,
    shifted_sqrt_W:wave,detector_sqrt_W:detector,
    section_rad:tau*input.instrument.length_nm*result.fine.lead.n_eff/wavelength_nm,
    full:{amplitude:recovered,lead_rad:D*beta},
    direct:{amplitude:q.direct.amplitude_sqrt_W,lead_rad:D*beta},
    lower:{amplitude:sub(A,q.basis_delta_sqrt_W),lead_rad:D*tau*q.basis_n_eff/wavelength_nm}};
}

module.exports=function rectscan(input) {
  const {wavelength_nm,bandwidth_THz:B,intervals:N=4,lead_nm:D,plane_shift_nm:z=0,
    reference_sqrt_W:ref,delays_fs:delays}=input;
  const center=299792.458/wavelength_nm;
  if (!input.guide || !input.instrument || !input.receive || !Number.isFinite(wavelength_nm) ||
      !(wavelength_nm>0) || !Number.isFinite(B) || B<center*1e-10 || B>center/5 ||
      !Number.isInteger(N) || N<4 || N>16 || N%2 || !Number.isFinite(D) || !Number.isFinite(z) ||
      z<0 || z>D || !Array.isArray(ref) || ref.length!==2 || !ref.every(Number.isFinite) ||
      !(mag(ref)>0 && Number.isFinite(mag(ref)**2)) || !Array.isArray(delays) || !delays.length || delays.length>1024 ||
      !delays.every(d=>Number.isFinite(d)&&Math.abs(d*center*1e-3)<1e8))
    throw new RangeError('need rectopen instrument, positive bandwidth, even intervals 4..16, lead, plane, nonzero reference and delays');
  const nodes=Array.from({length:N+1},(_,i)=>sample({...input,plane_shift_nm:z},center+B*(i/N-0.5)));
  const coarse=nodes.filter((_,i)=>i%2===0);
  let lead_midpoint_error_rad=0,max_roundtrip_step_rad=0,envelope_midpoint_error=0;
  for (let i=1;i<=N;i++) {
    const a=nodes[i-1],b=nodes[i];
    max_roundtrip_step_rad=Math.max(max_roundtrip_step_rad,2*Math.abs(a.section_rad-b.section_rad));
    if (i%2) {
      const c=nodes[i+1];
      lead_midpoint_error_rad=Math.max(lead_midpoint_error_rad,
        Math.abs(b.full.lead_rad-(a.full.lead_rad+c.full.lead_rad)/2));
      envelope_midpoint_error=Math.max(envelope_midpoint_error,
        mag(sub(b.full.amplitude,mul(add(a.full.amplitude,c.full.amplitude),[0.5,0])))/Math.sqrt(b.incident_W));
    }
  }
  const scan=delays.map(delay_fs=>{
    const full=observe(nodes,'full',ref,delay_fs);
    const direct=observe(nodes,'direct',ref,delay_fs);
    function change(q) {
      return {balanced_delta_W:full.balanced_W-q.balanced_W,
        visibility_delta:full.visibility-q.visibility,cross_error_W:mag(sub(full.cross_W,q.cross_W))};
    }
    return {delay_fs,...full,direct,frequency:change(observe(coarse,'full',ref,delay_fs)),
      basis:change(observe(nodes,'lower',ref,delay_fs))};
  });
  return {method:'flanged-guide-balanced-scan',center_THz:center,bandwidth_THz:B,intervals:N,
    plane_nm:-input.instrument.length_nm-z,detector_nm:-input.instrument.length_nm-D,
    lead_nm:D,reference_sqrt_W:ref,lead_midpoint_error_rad,envelope_midpoint_error,
    max_roundtrip_step_rad,sampling_warning:max_roundtrip_step_rad>Math.PI,
    nodes,scan};
};
