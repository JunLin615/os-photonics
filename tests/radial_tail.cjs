'use strict'
const assert=require('node:assert/strict')
const solve=require('../os_photonics/radialSphere.cjs')
const base={wavelength_nm:532,source:'synthetic',force_irradiance_W_m2:1000,
  counter:{amplitude:[0,1]},angles_deg:[0,45,90,135,180],steps:256,force_tail:true}
function check(q){
  const high=solve({...q,max_order:16})
  for(const L of [4,6,8]){
    const low=solve({...q,max_order:L})
    const t=low.standing.truncation
    console.log(L,low.standing.longitudinal_N,t.status,t.reason||t.sign,t.force_N,t.spin_torque_Nm,
      t.force_N<=3e-22,t.spin_torque_Nm<=1e-32)
    if(t.status!=='bounded')continue
    for(const row of high.terms.slice(L))for(const key of ['a','b'])
      assert.ok(Math.hypot(...row[key])<=t.coefficient*t.decay**(row.l-L-1))
    for(const [key,limit] of [['longitudinal_N',t.force_N],['scattered_first_nm2',t.recoil_nm2],
      ['absorption_nm2',t.absorption_nm2],['scattering_nm2',t.scattering_nm2]]){
      const x=low.standing[key],y=high.standing[key]
      // The real-arithmetic bound cannot resolve rounding of computed sums.
      const round=64*Number.EPSILON*(key==='longitudinal_N'?1e-18:Math.max(Math.abs(x),Math.abs(y)))
      assert.ok(Math.abs(x-y)<=limit+round)
    }
    for(const [i,row] of low.standing.angular.entries())for(const key of ['S1','S2']){
      const delta=row[key].map((v,j)=>v-high.standing.angular[i][key][j])
      assert.ok(Math.hypot(...delta)<=t.amplitude+1e-13)
    }
  }
}
for(const d of [-.001,.001]){
  const n=[1.5-d*17/32,.01]
  const q={...base,layers:[{outer_nm:71.04,n},{outer_nm:142.08,n,outer_n:[1.5+d*15/32,.01]}]}
  check(q)
  assert.equal(solve({...q,max_order:8}).standing.truncation.sign,d>0?'negative':'positive')
  assert.equal(solve({...q,force_tail:false}).standing.truncation,undefined)
  assert.throws(()=>solve({...q,force_tail:1}))
}
check({...base,counter:{amplitude:[-.2,.6]},layers:[{outer_nm:50,n:1.9},
  {outer_nm:140,n:[1.2,.1],outer_n:[1.6,.04]}]})
const hard=solve({...base,max_order:12,layers:[{outer_nm:142,n:[.5,.5]}]})
assert.equal(hard.standing.truncation.reason,'interior_energy')
