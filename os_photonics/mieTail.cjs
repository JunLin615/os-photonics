'use strict'
// Conditional truncation bound for the axial force of one or two
// plane waves. Retained multipoles are assumed exact.
module.exports=function tail(x,m,L,k,channel,counter=[0,0],delta=0){
  const l=L+1,s=x*x/2,h=s/l
  const unknown={status:'unresolved',from_order:l}
  if(!(h<1))return unknown
  const b=1+1/l,t=s/(2*l+3),n2=(Math.hypot(...m)+delta)**2,z=t*n2
  let lead=x
  for(let j=1;j<=l;j++)lead*=x*x/((2*j-1)*(2*j+1))
  const regular=Math.exp(z),irregular=1/(1-h)
  const err1=regular*(irregular+2*h*irregular**2/l)-1
  const err2=regular*(1+2*z/(l+1))*irregular-1
  function first(real,norm){
    const lower=real+1-norm*err1-b*err2
    const upper=lead*b*Math.exp(t+z)*(norm*(1+2*t/(l+1))+1+2*z/(l+1))
    return upper>0&&upper<lower?upper/(lower-upper):Infinity
  }
  const coefficient=Math.max(first(2*m[0]**2-n2,n2),first(1,1))
  const decay=x*x/((2*l+1)*(2*l+3)),ratio=x*x/(2*l+1)**2
  const factor=4*Math.PI/k**2*(1+Math.hypot(...counter))**2*(2*l+1)
  const extinction_nm2=factor*coefficient/(1-ratio)
  const scattering_nm2=factor*coefficient**2/(1-ratio*decay)
  const recoil_nm2=2*Math.sqrt(scattering_nm2*channel.scattering_nm2)+scattering_nm2
  const force_N=channel.irradiance_W_m2*1e-18/299792458*(extinction_nm2+recoil_nm2)
  if(!Number.isFinite(force_N)||!(scattering_nm2>0&&force_N>0))return unknown
  const f=channel.longitudinal_N
  return {status:'bounded',from_order:l,coefficient,decay,extinction_nm2,
    scattering_nm2,recoil_nm2,force_N,sign:f>force_N?'positive':f< -force_N?'negative':'unresolved'}
}
