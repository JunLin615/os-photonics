'use strict'
const harmonic=require('../os_photonics/harmonic.cjs')
const te=require('../os_photonics/grating.cjs')
const tm=require('../os_photonics/tm.cjs')
const sample={wavelength_nm:600,period_nm:960,spacing_nm:40,thickness_nm:160,
  fill:0.5,ridge:{n:1.4,sigma_S_m:1500},groove:{n:1},angle_deg:12}
const distance=([a,b],[c,d])=>Math.hypot(a-c,b-d)
const check=(v,message)=>{ if (!v) throw Error(message) }
const order=(g,m)=>g.orders.find(o=>o.m===m)
function discrepancy(g,ref) {
  return Math.max(...g.orders.flatMap(o=>{
    const p=order(ref,o.m)
    return [distance(o.r,p.r),distance(o.t,p.t),Math.abs(o.R-p.R),Math.abs(o.T-p.T)]
  }))
}
for (const polarization of ['s','p']) {
  const input={...sample,polarization}
  const coarse=harmonic(input), fine=harmonic({...input,spacing_nm:20})
  const reference=(polarization==='s'?te:tm)({...fine.equivalent_device,harmonics:8,slices:64})
  const err=discrepancy(fine,reference)
  check(err<0.012 && err<0.5*discrepancy(coarse,reference),'diffraction refinement')
  check(Math.abs(fine.A-reference.A)<0.001 &&
    Math.abs(fine.A-reference.A)<0.5*Math.abs(coarse.A-reference.A),'absorption refinement')
  for (const g of [fine,coarse,reference]) {
    const contrast=order(g,-1).T-order(g,1).T
    check(polarization==='s'? contrast>0.008 : contrast< -0.003,'asymmetric order powers')
  }

  // Mirror the grating and incident direction, then translate the ridge
  // through the periodic seam. The incident Bloch phase must cancel.
  const mirror=harmonic({...input,angle_deg:-12})
  const shifted=harmonic({...input,shift_nm:320})
  for (const g of [coarse,fine,mirror,shifted,harmonic({...input,courant:0.6})])
    check(g.orders.length===3 && g.A>0 && Math.abs(g.discrete_balance_error)<2e-12,
      'discrete flux including Joule loss')
  for (const o of coarse.orders) for (const key of ['r','t']) {
    const [x,y]=o[key], phi=-2*Math.PI*o.m/3
    const c=Math.cos(phi), s=Math.sin(phi)
    check(distance(o[key],order(mirror,-o.m)[key])<2e-12,'angle reversal')
    check(distance([x*c-y*s,x*s+y*c],order(shifted,o.m)[key])<2e-12,'translation')
  }

  // Vacuum propagation over exactly four grid intervals at nonzero kx.
  const air=harmonic({...input,fill:0})
  const kh=2*Math.PI*40/600
  const phase=4*Math.acos(2-Math.cos(kh*Math.sin(Math.PI/15))-kh*kh/2)
  check(air.R<1e-22 && air.A===0 &&
    distance(order(air,0).t,[Math.cos(phase),Math.sin(phase)])<2e-12,'vacuum phase')
}
for (const bad of [{angle_deg:90},{angle_deg:0,period_nm:1200,fill:1},
  {spacing_nm:30},{courant:0.9},{shift_nm:10},{substrate_n:1.2},{ridge:{n:1,sigma_S_m:-1}}]) {
  let rejected=false
  try { harmonic({...sample,polarization:'s',...bad}) } catch (e) { rejected=e instanceof RangeError }
  check(rejected,'unsafe grid or invalid parameters')
}
