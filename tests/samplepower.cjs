"use strict"
const prepare=require("../os_photonics/samplepower.cjs")
const film=require("../os_photonics/film.cjs")
const backside=require("../os_photonics/backside.cjs")
const layers=[{n:2.2,thickness_nm:79},{n:1.43,thickness_nm:117}]
const back_layers=[{n:1.28,thickness_nm:91},{n:1.91,thickness_nm:50}]
for(const stack of [
  {layers:[],substrate_n:1.5},
  {layers,substrate_n:1.5},
  {layers,incident_n:1.1,substrate_n:1.52,substrate_thickness_nm:10000,
    coherence:0,back_layers,exit_n:1.2},
  {layers,substrate_n:1.52,substrate_thickness_nm:10000,coherence:0}
])for(const polarization of ["s","p"])for(const angle_deg of [-52,0,34]){
  const fast=prepare(stack,angle_deg,polarization)
  const n=[stack.incident_n??1,...stack.layers.map(l=>l.n),stack.substrate_n]
  const plate=stack.coherence===0
  if(plate)n.push(...(stack.back_layers??[]).map(l=>l.n),stack.exit_n??1)
  for(const wavelength_nm of [465,625,920]){
    const ref=(plate?backside:film)({...stack,angle_deg,polarization,wavelength_nm})
    const sample=fast(n,wavelength_nm)
    for(const key of ["R","T"])if(!(Math.abs(sample[key]-ref[key])<1e-12))
      throw Error("Sample disagrees with field recurrence")
  }
}
if(prepare({layers:[]},60,"p")([1.5,1],600)!==null)throw Error("TIR guard")
