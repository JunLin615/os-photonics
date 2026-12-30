'use strict'
// Conditional bound in exact arithmetic with exact retained channels.
// No estimates for radial stepping, rounding or uncertainty of the input.
module.exports=function radialTail(shells,k,L,standing,counter){
  const l=L+1, x=k*shells.at(-1).right
  const unresolved=reason=>({status:'unresolved',from_order:l,reason})
  for(const {a,b,right} of shells){
    // Ensure Re(conj(y) r y'/p) >= 0 by integration by parts.
    // Re(1/epsilon) >= emin/max2² and Re(epsilon) <= max2.
    const emin=Math.min(a[0],b[0])**2-Math.max(a[1],b[1])**2
    const max2=Math.max(Math.hypot(...a),Math.hypot(...b))**2
    const size2=(k*right)**2
    if(!(l*(l+1)*emin>size2*max2**2&&l*(l+1)>size2*max2))
      return unresolved('interior_energy')
  }
  const h=x*x/(2*l)
  if(!(h<1))return unresolved('irregular_series')
  const D=1/(1-h), t=x*x/(2*(2*l+3))
  // Normalize by |v| + j |u| at omitted order j, v=r y'/p, u=y.
  const lower=Math.SQRT1_2-(D+2*h*D**2/l-1)
  let lead=x
  for(let j=1;j<=l;j++)lead*=x*x/((2*j-1)*(2*j+1))
  const upper=lead*(1+1/l)*Math.exp(t)*(1+2*t/(l+1))
  if(!(lower>upper&&upper>0))return unresolved('exterior_denominator')
  const coefficient=upper/(lower-upper)
  const decay=x*x/((2*l+1)*(2*l+3)), ratio=x*x/(2*l+1)**2
  const drive=1+Math.hypot(...counter)
  const factor=4*Math.PI/k**2*drive**2*(2*l+1)
  const amplitude=2*drive*(2*l+1)*coefficient/(1-ratio)
  const extinction_nm2=factor*coefficient/(1-ratio)
  const scattering_nm2=factor*coefficient**2/(1-ratio*decay)
  const recoil_nm2=2*Math.sqrt(scattering_nm2*standing.scattering_nm2)+scattering_nm2
  const absorption_nm2=extinction_nm2+scattering_nm2
  const scale=standing.irradiance_W_m2*1e-18/299792458
  const force_N=scale*(extinction_nm2+recoil_nm2)
  const spin_torque_Nm=scale*absorption_nm2*1e-9/k
  const bounds={amplitude,extinction_nm2,scattering_nm2,recoil_nm2,absorption_nm2,force_N,spin_torque_Nm}
  if(!Object.values(bounds).every(v=>Number.isFinite(v)&&v>0))return unresolved('arithmetic')
  const f=standing.longitudinal_N
  const sign=f>force_N?'positive':f< -force_N?'negative':'unresolved'
  return {status:'bounded',from_order:l,coefficient,decay,...bounds,sign}
}
