"use strict"
const plate=require("./backside.cjs")
const film=require("./film.cjs")
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const dot=([a,b],[c,d])=>a*c+b*d
const mag=a=>Math.hypot(...a)

module.exports=function walkoff({source,stack,waist_nm:w,reflection_x_nm:xr=0,
  transmission_x_nm:xt,returns:n=24,atol=1e-8}){
  if(typeof source!=="string"||!source.trim()||!(Number.isFinite(w)&&w>0)||
    !Number.isInteger(n)||n<1||n>512||!(Number.isFinite(atol)&&atol>0))
    throw Error("Invalid Gaussian footprint or return budget")
  const plane=plate(stack),{coefficient,g,coherence:mu}=plate.reflection(stack)
  const front=film(stack)
  const theta=plane.substrate_angle_deg*Math.PI/180
  const step=2*stack.substrate_thickness_nm*Math.tan(theta)
  if(xt===undefined)xt=step/2
  if(![xr,xt,step].every(Number.isFinite)||!(mag(g)<1))throw Error("Invalid walkoff or feedback")
  const back=film({incident_n:front.indices.at(-1)[0],substrate_n:stack.exit_n??1,
    layers:stack.back_layers??[],angle_deg:plane.substrate_angle_deg,
    wavelength_nm:stack.wavelength_nm,polarization:stack.polarization})
  const t0=Math.sqrt(front.T*back.T*plane.single_pass_power)
  const overlap=x=>Math.exp(-.5*(x/w)**2)
  function sum(amps,origin,center){
    const projection=amps.map((_,i)=>overlap(origin+i*step-center))
    let total=0,coupled=0,norm=0
    for(let i=0;i<amps.length;i++){
      norm+=mag(amps[i])
      for(let j=0;j<=i;j++){
        const power=(i===j?1:2*mu**(i-j))*dot(amps[i],amps[j])
        total+=power*overlap((i-j)*step)
        coupled+=power*projection[i]*projection[j]
      }
    }
    const tail=mag(amps.at(-1))*mag(g)/(1-mag(g))
    const truncation=tail*(2*norm+tail)
    if(![total,coupled,truncation].every(Number.isFinite))throw Error("Unresolved path sum")
    return {total,coupled,center_nm:center,truncation}
  }
  const R=[front.r,coefficient],T=[[t0,0]]
  for(let i=1;i<=n;i++){
    T.push(mul(T.at(-1),g))
    if(i<n)R.push(mul(R.at(-1),g))
  }
  const reflection=sum(R,0,xr),transmission=sum(T,step/2,xt)
  const residual=1-reflection.total-transmission.total
  return {source,plane,step_nm:step,reflection,transmission,residual,
    status:Math.max(reflection.truncation,transmission.truncation)<=atol?"sampled":"unresolved"}
}
