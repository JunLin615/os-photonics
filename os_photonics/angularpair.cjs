'use strict'
const band=require('./rayleighband.cjs')
const pair=x=>Array.isArray(x) && x.length===2
const nonnegative=x=>pair(x) && x.every(v=>Number.isFinite(v) && v>=0)
const apply=(M,x)=>M.map(([a,b])=>a*x[0]+b*x[1])
const norm=M=>Math.max(...M.map(([a,b])=>Math.abs(a)+Math.abs(b)))

module.exports=function angularpair(input) {
  const {source,device,lines_nm,powers_mW,noise_mW,receivers,divergence,
    harmonics,panels,stokes,atol,receiver_harmonics}=input
  if (!nonnegative(lines_nm) || !(lines_nm[0]>0 && lines_nm[1]>lines_nm[0]) ||
      !nonnegative(powers_mW) || !nonnegative(noise_mW) || !pair(receivers) ||
      !receivers.every(c=>c && Array.isArray(c.axis)) ||
      ['lines','spectrum','cone'].some(k=>input[k]!==undefined))
    throw new RangeError('Use increasing positive lines_nm, two receivers and nonnegative powers_mW and noise_mW')
  // Both observations assume the same stationary source. Overlapping
  // cones are allowed because the receivers are sequential settings.
  const runs=receivers.map(cone=>band({source,device,lines:lines_nm.map(w=>[w,1]),
    divergence,cone,harmonics,panels,stokes,atol,receiver_harmonics}))
  const channels=runs.map(r=>({cone:r.cone,status:r.status,evaluations:r.evaluations,
    lines:r.by_line.map(l=>({
      wavelength_nm:l.wavelength_nm,collected:l.collected,geometry_error:l.geometry_error,
      orders:l.orders.filter(o=>o.accepted_weight>0),
      radial:l.radial.collected,azimuthal:l.azimuthal.collected,fourier:l.fourier.collected,
      error:l.error,receiver_audit:l.receiver_audit
    }))}))
  const matrix=channels.map(r=>r.lines.map(l=>l.collected))
  // Sensitivity scenario only. Sampled changes do not bound the tail.
  const changes=channels.map(r=>r.lines.map(l=>l.radial+l.azimuthal+l.fourier+l.geometry_error+
    (l.receiver_audit?.steps.reduce((s,v)=>s+v.absolute_change+v.radial_change,0)??0)))
  const signal_mW=apply(matrix,powers_mW)
  const leakage_mW=matrix.map((r,i)=>r[1-i]*powers_mW[1-i])
  const leakage_fraction=signal_mW.map((s,i)=>s>0?leakage_mW[i]/s:null)
  const wrong_to_intended=matrix.map((r,i)=>r[i]>0?r[1-i]/r[i]:null)
  const [[a,b],[c,d]]=matrix, det=a*d-b*c
  const scale=norm(matrix)
  const nominal_rank_two=Math.abs(det)>64*Number.EPSILON*scale*scale
  let sensitivity=null
  if (nominal_rank_two) {
    const inverse=[[d,-b],[-c,a]].map(row=>row.map(v=>v/det))
    const gain=inverse.map(row=>row.map(Math.abs))
    const noise_only_mW=apply(gain,noise_mW)
    const model_only_mW=apply(gain,apply(changes,powers_mW))
    const combined_mW=noise_only_mW.map((v,i)=>v+model_only_mW[i])
    const perturbation_norm=Math.max(...apply(gain,apply(changes,[1,1])))
    sensitivity={inverse,condition_inf:scale*norm(inverse),noise_only_mW,model_only_mW,
      combined_mW,perturbation_norm,rank_stable_in_scenario:perturbation_norm<1,
      above_error:powers_mW.map((p,i)=>p>combined_mW[i])}
    if (![...inverse.flat(),sensitivity.condition_inf,perturbation_norm,...combined_mW].every(Number.isFinite))
      throw new RangeError('Unresolved power sensitivity scale')
  }
  if (![...signal_mW,...leakage_mW,...wrong_to_intended.filter(v=>v!==null)].every(Number.isFinite))
    throw new RangeError('Unresolved signal scale')
  return {source,device,lines_nm,powers_mW,noise_mW,channels,
    divergence:runs[0].divergence,harmonics:runs[0].harmonics,panels:runs[0].panels,
    atol:runs[0].atol,stokes:runs[0].stokes,matrix,changes,signal_mW,leakage_mW,
    leakage_fraction,wrong_to_intended,det,nominal_rank_two,sensitivity,
    optical_status:runs.every(r=>r.status==='sampled')?'sampled':'unresolved'}
}
