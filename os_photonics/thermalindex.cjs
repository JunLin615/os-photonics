"use strict"
function check(x,m){if(!x)throw new RangeError(m)}
const indexAt=require("./materials.cjs").indexAt
// Evaluate n+i k at the target wavelength before interpolating in K.
// Only the bracketing spectra need wavelength coverage.
function sampled(spec,w,t){
  const {source,kind,planes}=spec
  check(Number.isFinite(t)&&typeof source==="string"&&source.trim()&&["measured","synthetic","calculated"].includes(kind)&&
    Array.isArray(planes)&&planes.length>=2&&planes.length<=256&&planes.every((p,i)=>
      Number.isFinite(p.temperature_K)&&p.temperature_K>0&&
      (!i||p.temperature_K>planes[i-1].temperature_K)&&p.material!==undefined&&p.material?.model!=="temperature"),
    "Supply sourced increasing temperature planes")
  const j=planes.findIndex(p=>p.temperature_K>=t)
  check(j>=0&&t>=planes[0].temperature_K,"Outside thermal index coverage")
  const high=planes[j],b=indexAt(high.material,w)
  const low=high.temperature_K===t?high:planes[j-1]
  const f=high===low?0:(t-low.temperature_K)/(high.temperature_K-low.temperature_K)
  const a=high===low?b:indexAt(low.material,w)
  const n=a.map((x,i)=>(1-f)*x+f*b[i])
  return {n,thermal_sample:{source,kind,temperature_K:t,
    bracket_K:[low.temperature_K,high.temperature_K],upper_weight:f}}
}

module.exports=sampled
