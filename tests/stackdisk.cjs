'use strict'
const angular=require('../os_photonics/anglebound.cjs')
const band=require('../os_photonics/bandbound.cjs')
const backside=require('../os_photonics/backside.cjs')
const check=x=>{ if (!x) throw Error('finite plate bound mismatch') }
const stack={substrate_n:1.5,substrate_thickness_nm:1e6,coherence:0}
const model={stack,range_nm:[500,600],polarization:'s',angle_deg:0,max_intervals:32}
const t=band(model)
const incoherent=0.96/1.04
check(t.mean_T.every(x=>Math.abs(x-incoherent)<1e-10))
const fringes=band({...model,stack:{...stack,coherence:1}})
check(fringes.status==='unresolved' && fringes.mean_T[1]===1)
check(fringes.mean_T[0]<=incoherent**2+1e-10)
for (const polarization of ['s','p']) for (const coherence of [0,0.15,1]) {
  const coated={...stack,coherence,layers:[{n:1.8,thickness_nm:80}],
    back_layers:[{n:1.25,thickness_nm:130}]}
  const result=band({...model,polarization,stack:coated,angle_deg:40})
  for (const {min,max,range_nm:[a,b]} of result.intervals) for (let i=1;i<5;i++) {
    const point=backside({...coated,polarization,wavelength_nm:a+(b-a)*i/5,angle_deg:40})
    check(point.T>=min-1e-10 && point.T<=max+1e-10)
  }
  const angles=angular({stack:coated,polarization,wavelength_nm:532,range_deg:[30,45],
    scale_range:[0.98,1.02],quantity:'R',limit:0.75,max_depth:5})
  check(angles.evaluations>0)
}
for (const extra of [{coherence:undefined},{alpha_power_m_inv:10},{substrate_thickness_nm:undefined}]) {
  let failed=false
  try { band({...model,stack:{...stack,...extra}}) } catch(e) { failed=e instanceof RangeError }
  check(failed)
}
