"use strict"
// Uniform receive quadrature error over a closed translation segment.
// All source moments are held fixed, including any errors in those moments.
module.exports=function cone(port,probe,moments,k,lambda,n,radial,azimuth,power_W,scan){
  const angle=Math.asin(port.na/n),span=scan.half_span_nm
  let rho=0,lateral=0,strength=0
  for(const {moment_nm3,center_nm} of moments){
    strength+=Math.hypot(...moment_nm3.flat())
    for(const sign of [-1,1]){
      const d=center_nm.map((v,i)=>v-port.focus_nm[i]+sign*span[i])
      rho=Math.max(rho,k*Math.hypot(...d))
      lateral=Math.max(lateral,k*Math.hypot(d[0],d[1]))
    }
  }
  const norm=probe.incident_norm,scale=strength*k*k/lambda*Math.sqrt(probe.omega)
  // Bound each of the two integral differences before normalizing.
  let polar=1+norm,phi=2
  for(let j=1;j<=100;j++){
    const h=j/20,r=Math.exp(h),y=angle*Math.sinh(h)/2
    const a=Math.log(8*Math.PI*angle/probe.omega)+2*y+rho*Math.sinh(y)-
      (2*radial-1)*h-Math.log(r-1)
    const b=Math.log(2)+(Math.abs(port.charge)+2)*h+lateral*Math.sinh(h)-
      azimuth*h-Math.log1p(-Math.exp(-azimuth*h))
    polar=Math.min(polar,Math.exp(a))
    phi=Math.min(phi,Math.exp(b))
  }
  const terms={polar:scale*polar,azimuth:scale*norm*phi,
    normalization:scale*Math.sqrt(norm)*Math.abs(1-Math.sqrt(norm))}
  const delta=terms.polar+terms.azimuth+terms.normalization
  function widen([lo,hi]){
    return [power_W*Math.max(0,Math.sqrt(lo/power_W)-delta)**2,
      power_W*(Math.sqrt(hi/power_W)+delta)**2]
  }
  const minimum_W=widen(scan.minimum_W),maximum_W=widen(scan.maximum_W)
  if(![delta,...minimum_W,...maximum_W].every(Number.isFinite))
    throw Error("Unresolved receive quadrature")
  return {fixed_moments:true,amplitude_error:delta,terms,minimum_W,maximum_W}
}
