'use strict'
const band=require('../os_photonics/bandbound.cjs')
const plate=require('../os_photonics/backside.cjs')
const check=ok=>{if(!ok)throw Error('Band/process enclosure regression')}
const stack={layers:[{n:2,thickness_nm:100}],substrate_n:1.5,substrate_thickness_nm:1e6,
  coherence:0,back_layers:[{n:1.3,thickness_nm:110}]}
const query={stack,range_nm:[500,530],polarization:'p',angle_deg:0,
  angle_range_deg:[-4,2],scale_range:[1.005,1.01],layer_radius_nm:[.2,.3],max_intervals:24}
const a=band(query)
check(a.mean_T[1]-a.mean_T[0]<.04)
for(const {range_nm:[lo,hi],min,max} of a.intervals)
  for(const angle_deg of [-4,0,2]) for(const f of query.scale_range)
    for(const delta of [-1,1]) for(const wavelength_nm of [lo,(lo+hi)/2,hi]) {
      const {T}=plate({...stack,angle_deg,wavelength_nm,polarization:'p',
        layers:[{n:2,thickness_nm:100*f+.2*delta}],
        back_layers:[{n:1.3,thickness_nm:110*f-.3*delta}]})
      check(min<=T && T<=max)
    }
for(const invalid of [{layer_radius_nm:[1]},{angle_range_deg:[1,4]},{scale_range:[1,.99]}]) {
  let rejected=false
  try { band({...query,...invalid}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected)
}
