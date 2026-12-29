'use strict'
const band=require('./rayleighband.cjs')
const pair=x=>Array.isArray(x) && x.length===2
const nonnegative=x=>pair(x) && x.every(v=>Number.isFinite(v) && v>=0)
const apply=(M,x)=>M.map(([a,b])=>a*x[0]+b*x[1])
const norm=M=>Math.max(...M.map(([a,b])=>Math.abs(a)+Math.abs(b)))

function observe(input,cache) {
  const {source,device,lines_nm,powers_mW,noise_mW,receivers,divergence,
    harmonics,panels,stokes,atol,receiver_harmonics}=input
  if (!nonnegative(lines_nm) || !(lines_nm[0]>0 && lines_nm[1]>lines_nm[0]) ||
      !nonnegative(powers_mW) || !nonnegative(noise_mW) || !pair(receivers) ||
      !receivers.every(c=>c && Array.isArray(c.axis)) ||
      ['lines','spectrum','cone'].some(k=>input[k]!==undefined))
    throw new RangeError('Use increasing positive lines_nm, two receivers and nonnegative powers_mW and noise_mW')
  // Both observations assume the same stationary source. Overlapping
  // cones are allowed because the receivers are sequential settings.
  const runs=receivers.map(cone=>{
    const key=JSON.stringify([lines_nm,cone.axis,cone.na])
    if (!cache.has(key)) cache.set(key,band({source,device,lines:lines_nm.map(w=>[w,1]),
      divergence,cone,harmonics,panels,stokes,atol,receiver_harmonics}))
    return cache.get(key)
  })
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

function offsets(v=0) {
  if (Number.isFinite(v)) return [v,v]
  if (pair(v) && v.every(Number.isFinite)) return v
  throw new RangeError('Use a signed scalar or two finite offsets')
}

module.exports=function angularpair(input) {
  const cases=input.offsets
  if (cases!==undefined && (!Array.isArray(cases) || cases.length<1 || cases.length>3))
    throw new RangeError('Use 1 to 3 offset cases')
  const cache=new Map()
  const nominal=observe(input,cache)
  if (!cases) return nominal
  nominal.offsets=cases.map(spec=>{
    if (!spec || !Object.keys(spec).length ||
        !Object.keys(spec).every(k=>['pointing_y_deg','wavelength_nm'].includes(k)))
      throw new RangeError('Specify pointing_y_deg or wavelength_nm offsets')
    const pointing_y_deg=offsets(spec.pointing_y_deg)
    const wavelength_nm=offsets(spec.wavelength_nm)
    const lines_nm=input.lines_nm.map((w,j)=>w+wavelength_nm[j])
    const receivers=input.receivers.map(({axis:[x,y,z],na},i)=>{
      // Right handed active rotation about the fixed laboratory y axis.
      const theta=pointing_y_deg[i]*Math.PI/180
      const c=Math.cos(theta), s=Math.sin(theta)
      const axis=[c*x+s*z,y,c*z-s*x]
      if (!(Math.abs(pointing_y_deg[i])<90 && Math.abs(axis[2])>1e-12 && axis[2]*z>0))
        throw new RangeError('Keep each receiver on its original output side')
      return {axis,na}
    })
    const shifted=observe({...input,receivers,lines_nm},cache)
    const matrix_change=shifted.matrix.map((r,i)=>r.map((v,j)=>v-nominal.matrix[i][j]))
    const signal_change_mW=apply(matrix_change,input.powers_mW)
    const bias_mW=nominal.sensitivity?apply(nominal.sensitivity.inverse,signal_change_mW):null
    const leakage_change=shifted.leakage_fraction.map((v,i)=>{
      const ref=nominal.leakage_fraction[i]
      return v===null || ref===null?null:v-ref
    })
    const sampled_change=shifted.changes.map((r,i)=>r.map((v,j)=>v+nominal.changes[i][j]))
    if (![...signal_change_mW,...(bias_mW??[])].every(Number.isFinite))
      throw new RangeError('Unresolved offset scale')
    return {pointing_y_deg,wavelength_nm,lines_nm,receivers,matrix:shifted.matrix,
      matrix_change,sampled_change,signal_mW:shifted.signal_mW,signal_change_mW,
      leakage_fraction:shifted.leakage_fraction,leakage_change,bias_mW,
      condition_inf:shifted.sensitivity?.condition_inf??null,
      optical_status:nominal.optical_status==='sampled' && shifted.optical_status==='sampled'?
        'sampled':'unresolved'}
  })
  nominal.unique_settings=cache.size
  nominal.total_evaluations=[...cache.values()].reduce((s,r)=>s+r.evaluations,0)
  return nominal
}
