'use strict'
const bound=require('../os_photonics/bandbound.cjs')
const film=require('../os_photonics/film.cjs')
const fit=require('../os_photonics/oscfit.cjs')
const example=require('../os_photonics/examples.cjs').oscfit
const n=fit(example).material
const input={method:'transmission',angle_deg:47,polarization:'p',range_nm:[460,710],
  stack:{substrate_n:1.5,layers:[{n,thickness_nm:121}]}}
function check(ok) {if(!ok) throw Error('transmission enclosure')}
const out=bound(input)
check(out.status==='bounded' && out.mean_T[0]>.83 && out.mean_T[1]<.85)
check(bound({...input,max_intervals:1}).status==='unresolved')
for(const polarization of ['s','p']) for(const material of [
  n, {source:'synthetic',samples:[[460,1.2,.03],[532,1.5,.6],[710,1.6,.1]]},
  {source:'synthetic',model:'sellmeier',terms:[[1,40000]],valid_nm:[460,710]},
  {source:'synthetic',model:'lorentz',terms:[[.001,535,.0001]],valid_nm:[460,710]}
]) {
  const stack={substrate_n:1.5,layers:[{n:material,thickness_nm:95},{n:[1.3,.01],thickness_nm:60}]}
  const result=bound({...input,stack,polarization,max_intervals:64})
  for(const {min,max,range_nm:[a,b]} of result.intervals) {
    for(const f of [.19,.79]) {
      const {T}=film({...stack,polarization,angle_deg:47,wavelength_nm:a+(b-a)*f})
      check(T>=min && T<=max)
    }
  }
}
let rejected=false
try {bound({...input,stack:{...input.stack,coherence:0,substrate_thickness_nm:1e6}})}
catch(e){rejected=e instanceof RangeError}
check(rejected)
