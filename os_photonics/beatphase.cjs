"use strict"
// Signed Joules for one coherent pair as the second source phase varies.
module.exports=function envelope(coefficients_J,range_rad=[-Math.PI,Math.PI]){
  const [a,b,c]=coefficients_J
  if(!Array.isArray(range_rad)||range_rad.length!==2||
    !range_rad.every(x=>Number.isFinite(x)&&Math.abs(x)<=1e5)||range_rad[1]<range_rad[0])
    throw Error("Use an ordered additive second-line phase interval")
  const [l,h]=range_rad,points=[l,h],peak=Math.atan2(c,b)
  for(const v of [peak,peak+Math.PI]){
    const t=v+2*Math.PI*Math.ceil((l-v)/(2*Math.PI))
    if(t<=h)points.push(Math.max(l,t))
  }
  const samples=points.map(x=>({phase_rad:x,energy_J:a+b*Math.cos(x)+c*Math.sin(x)}))
  samples.sort((x,y)=>x.energy_J-y.energy_J)
  const low=samples[0],high=samples.at(-1)
  return {coefficients_J,range_rad,low,high,worst_abs_J:Math.max(Math.abs(low.energy_J),Math.abs(high.energy_J))}
}
