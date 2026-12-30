"use strict"
// Uniform receive quadrature error over a closed translation segment.
// All source moments are held fixed, including any errors in those moments.
function errors(port,probe,moments,k,lambda,n,radial,azimuth,span){
  const angle=Math.asin(port.na/n)
  let rho=0,lateral=0,strength=0
  for(const {moment_nm3,center_nm} of moments){
    strength+=Math.hypot(...moment_nm3.flat())
    for(const sign of [-1,1]){
      const d=center_nm.map((v,i)=>v-port.focus_nm[i]+sign*span[i])
      rho=Math.max(rho,k*Math.hypot(...d))
      lateral=Math.max(lateral,k*Math.hypot(d[0],d[1]))
    }
  }
  const norm=probe.incident_norm,scale=Math.sqrt(probe.omega)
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
  return {terms,strength}
}
module.exports=function cone(port,probe,moments,k,lambda,n,radial,azimuth,power_W,scan,source,beam,device,residual){
  const args=[moments,k,lambda,n,radial,azimuth]
  const {terms,strength}=errors(port,probe,...args,scan.half_span_nm)
  for(const key of Object.keys(terms)) terms[key]*=strength*k*k/lambda
  let delta=terms.polar+terms.azimuth+terms.normalization
  function widen([lo,hi]){
    return [power_W*Math.max(0,Math.sqrt(lo/power_W)-delta)**2,
      power_W*(Math.sqrt(hi/power_W)+delta)**2]
  }
  const minimum_W=widen(scan.minimum_W),maximum_W=widen(scan.maximum_W)
  if(![delta,...minimum_W,...maximum_W].every(Number.isFinite))
    throw Error("Unresolved receive quadrature")
  const fixed={fixed_moments:true,amplitude_error:delta,terms,minimum_W,maximum_W}
  if(device.sphere||device.interaction==="fft"||moments.length>512){
    scan.coupled={status:"unsupported"}
    return fixed
  }
  // Block infinity norm with Euclidean field vectors in each cell.
  let contraction=0,total=0
  for(const i of moments){
    let row=0
    total+=Math.hypot(...i.alpha_nm3)
    for(const j of moments)if(i!==j){
      const r=device.pitch_nm*Math.hypot(...i.ijk.map((v,l)=>v-j.ijk[l]))
      const t=k*r
      row+=Math.hypot(...j.alpha_nm3)*Math.max(Math.hypot(t*t-1,t),2*Math.hypot(1,t))/r**3
    }
    contraction=Math.max(contraction,row)
  }
  if(!Number.isFinite(contraction)||contraction>=1){
    scan.coupled={status:"no_contraction"}
    return fixed
  }
  const inc=errors(source,beam,...args,[0,0,0]).terms
  const rhs_error=inc.polar+inc.azimuth+inc.normalization
  const absolute_residual=residual*Math.sqrt(moments.length*beam.omega*beam.incident_norm)
  const gain=k*k/lambda*Math.sqrt(probe.omega)*total/(1-contraction)
  delta+=gain*(rhs_error+absolute_residual)
  const coupled={status:"bounded_dipoles",contraction,rhs_error,absolute_residual,
    gain,amplitude_error:delta,minimum_W:widen(scan.minimum_W),maximum_W:widen(scan.maximum_W)}
  scan.coupled=[delta,...coupled.minimum_W,...coupled.maximum_W].every(Number.isFinite)?
    coupled:{status:"unresolved"}
  return fixed
}
