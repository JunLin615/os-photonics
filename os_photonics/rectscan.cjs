'use strict';
const rectopen=require('./rectopen.cjs');
const {sector}=require('./rectvector.cjs');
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
  const angle=q=>q[key].relative_rad-tau*q.frequency_THz*delay*1e-3;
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
  const extra=D-input.reference_lead_nm;
  const lowerA=sub(A,q.basis_delta_sqrt_W);
  const lowerBeta=tau*q.basis_n_eff/wavelength_nm;
  const audit={};
  if (input.lead_check) {
    // Refine just the instrument phase. Retain the two separately
    // computed junction waves when varying the propagation basis.
    const {guide}=input.instrument;
    const spec={...guide,spacing_nm:1,wavelength_nm,core_cells:guide.core_nm,
      padding_cells:input.box_nm.map((v,i)=>(v-guide.core_nm[i])/2)};
    for (const order of [6,8,10]) {
      const mode=sector(spec,order,input.polarization,0);
      if (mode.status!=='propagating') throw new RangeError('unresolved refined lead');
      const relative_rad=tau*mode.n_eff*extra/wavelength_nm;
      audit['order'+order]={n_eff:mode.n_eff,relative_rad,amplitude:recovered};
      audit['lowerOrder'+order]={relative_rad,amplitude:lowerA};
    }
    audit.lowerJunction={relative_rad:extra*beta,amplitude:lowerA};
    audit.lowerLead={relative_rad:extra*lowerBeta,amplitude:recovered};
  }
  if (!(Math.abs(extra*beta)<1e9)) throw new RangeError('unresolved reference arm phase');
  return {...audit,frequency_THz,wavelength_nm,incident_W:result.receive_mode.incident_W,
    reciprocity_error:q.reciprocity_error_normalized,reference_error:error,
    shifted_sqrt_W:wave,detector_sqrt_W:detector,
    section_rad:tau*input.instrument.length_nm*result.fine.lead.n_eff/wavelength_nm,
    full:{amplitude:recovered,lead_rad:D*beta,relative_rad:extra*beta},
    direct:{amplitude:q.direct.amplitude_sqrt_W,lead_rad:D*beta,relative_rad:extra*beta},
    lower:{amplitude:lowerA,lead_rad:D*lowerBeta,relative_rad:extra*lowerBeta}};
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
  const {reference_lead_nm=0,lead_check=false,lead_index_tolerance=0}=input;
  if (![reference_lead_nm,lead_index_tolerance].every(x=>Number.isFinite(x)&&x>=0) ||
      typeof lead_check!=='boolean' || (lead_index_tolerance>0 && !lead_check))
    throw new RangeError('need nonnegative reference lead and index tolerance, boolean lead_check');
  const nodes=Array.from({length:N+1},(_,i)=>sample({...input,reference_lead_nm,plane_shift_nm:z},center+B*(i/N-0.5)));
  const coarse=nodes.filter((_,i)=>i%2===0);
  let lead_midpoint_error_rad=0,max_roundtrip_step_rad=0,envelope_midpoint_error=0;
  for (let i=1;i<=N;i++) {
    const a=nodes[i-1],b=nodes[i];
    max_roundtrip_step_rad=Math.max(max_roundtrip_step_rad,2*Math.abs(a.section_rad-b.section_rad));
    if (i%2) {
      const c=nodes[i+1];
      lead_midpoint_error_rad=Math.max(lead_midpoint_error_rad,
        Math.abs(b.full.relative_rad-(a.full.relative_rad+c.full.relative_rad)/2));
      envelope_midpoint_error=Math.max(envelope_midpoint_error,
        mag(sub(b.full.amplitude,mul(add(a.full.amplitude,c.full.amplitude),[0.5,0])))/Math.sqrt(b.incident_W));
    }
  }
  // Common index error affects only the differential physical length.
  const phase_limit_rad=tau*Math.abs(D-reference_lead_nm)*lead_index_tolerance/nodes[N].wavelength_nm;
  if (!Number.isFinite(phase_limit_rad)) throw new RangeError('unresolved index tolerance');
  const scan=delays.map(delay_fs=>{
    const full=observe(nodes,'full',ref,delay_fs);
    const direct=observe(nodes,'direct',ref,delay_fs);
    function change(q) {
      return {balanced_delta_W:full.balanced_W-q.balanced_W,
        visibility_delta:full.visibility-q.visibility,cross_error_W:mag(sub(full.cross_W,q.cross_W))};
    }
    let audit;
    if (lead_check) {
      const reading=key=>observe(nodes,key,ref,delay_fs).balanced_W;
      const lower=reading('lower'),lowerJunction=reading('lowerJunction'),lowerLead=reading('lowerLead');
      const refined=[6,8,10].map(order=>({order,balanced_W:reading('order'+order),
        lower_junction_W:reading('lowerOrder'+order)}));
      // Average both paths through the 2x2 phase/junction grid so the
      // two contributions sum to the actual nested-order difference.
      const junction_delta_W=((full.balanced_W-lowerJunction)+(lowerLead-lower))/2;
      const propagation_delta_W=((full.balanced_W-lowerLead)+(lowerJunction-lower))/2;
      const powers=[full.balanced_W,lower,lowerJunction,lowerLead,
        ...refined.flatMap(v=>[v.balanced_W,v.lower_junction_W])];
      const radius=4*Math.sqrt(full.signal_W)*Math.sqrt(full.reference_W)*Math.sin(Math.min(Math.PI,phase_limit_rad)/2);
      const floor=1e-12*(full.signal_W+full.reference_W);
      const sign=(lo,hi)=>lo>floor?'positive':hi< -floor?'negative':'undetermined';
      audit={lower_W:lower,lower_junction_W:lowerJunction,lower_lead_W:lowerLead,
        junction_delta_W,propagation_delta_W,refined,
        interaction_W:full.balanced_W+lower-lowerJunction-lowerLead,
        sampled_sign:sign(Math.min(...powers),Math.max(...powers)),
        ...(lead_index_tolerance>0?{conditional_radius_W:radius,
          conditional_sign:sign(full.balanced_W-radius,full.balanced_W+radius)}:{})};
    }
    return {...(audit?{lead_check:audit}:{}),delay_fs,...full,direct,frequency:change(observe(coarse,'full',ref,delay_fs)),
      basis:change(observe(nodes,'lower',ref,delay_fs))};
  });
  return {method:'flanged-guide-balanced-scan',center_THz:center,bandwidth_THz:B,intervals:N,
    plane_nm:-input.instrument.length_nm-z,detector_nm:-input.instrument.length_nm-D,
    lead_nm:D,reference_lead_nm,lead_index_tolerance,phase_limit_rad,reference_sqrt_W:ref,lead_midpoint_error_rad,envelope_midpoint_error,
    max_roundtrip_step_rad,sampling_warning:max_roundtrip_step_rad>Math.PI,
    nodes,scan};
};
