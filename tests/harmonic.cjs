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

const film=require('../os_photonics/film.cjs')
const absorption={source:'synthetic',incident_W_m2:1000,length_y_m:0.001,center_m:[0,0,0]}
const layers=[
  {thickness_nm:80,fill:0.5,shift_nm:120,ridge:{n:1.3,sigma_S_m:4000},groove:{n:1}},
  {thickness_nm:40,fill:1,ridge:{n:1.5,sigma_S_m:2000},groove:{n:1}}]
const stack={wavelength_nm:600,period_nm:480,spacing_nm:40,angle_deg:15,absorption,layers}
const sum=v=>v.reduce((a,b)=>a+b,0)
const near=(a,b)=>check(Math.abs(a-b)<1e-18,'heat or flux mismatch')
for (const polarization of ['s','p']) {
  for (const courant of [0,0.6]) {
    const out=harmonic({...stack,polarization,courant})
    const h=out.absorption
    near(h.incident_period_W,480e-9*Math.cos(Math.PI/12))
    near(h.total_W,out.A*h.incident_period_W)
    for (const row of [h.layer_W,h.column_W,h.depth_W,h.power_W]) near(sum(row),h.total_W)
    for (const error of [h.mapping_error_W,h.flux_error_W,h.cell_l1_error_W,h.seam_error_W])
      near(error,0)
    check(h.layer_W.every(v=>v>0),'both layers must absorb')
    const [N,,D]=h.grid.shape
    for (let z=0;z<D;z++) for (let x=0;x<N;x++) {
      const i=z*N+x, sigma=z===2 ? 2000 : x>=6 ? 4000 : 0
      const power=h.power_W[i]
      near(power,h.grid.generation_W_m3[i]*h.cell_volume_m3)
      near(power,h.flux_x_W[z][x]-h.flux_x_W[z][x+1]+h.flux_z_W[z][x]-h.flux_z_W[z+1][x])
      if (!sigma) check(power===0,'interface must not heat the vacuum')
      if (polarization==='s') {
        near(power,sigma*Math.hypot(...h.field.Ey_V_m[z][x])**2*h.cell_volume_m3/2)
      } else {
        near(power,sum(Object.values(h.half_cell_W).map(row=>row[i])))
        near(h.half_cell_W.z_minus[i],sigma*Math.hypot(...h.field.Ex_V_m[z][x])**2*h.cell_volume_m3/4)
      }
    }
    if (polarization==='p') {
      const phase=2*Math.PI*480/600*Math.sin(Math.PI/12)
      for (const row of h.field.Ez_V_m) {
        const [a,b]=row[0], c=Math.cos(phase), s=Math.sin(phase)
        check(distance(row[N],[a*c-b*s,b*c+a*s])<1e-9,'physical Bloch seam')
      }
      // At the shared z face the two cells see one E but different sigma.
      near(h.half_cell_W.z_plus[2*N-1],2*h.half_cell_W.z_minus[3*N-1])
    }
    const moved=harmonic({...stack,polarization,courant,
      layers:[{...layers[0],shift_nm:200},layers[1]]}).absorption
    h.column_W.forEach((v,i)=>near(v,moved.column_W[(i+2)%N]))
  }

  // Unpatterned limit against a scalar film recursion, separately by layer.
  function error(spacing_nm) {
    const result=harmonic({...stack,polarization,spacing_nm,period_nm:240,
      layers:layers.map(l=>({...l,fill:1}))})
    const device=result.equivalent_device, h=result.absorption
    const ref=film({...device,polarization,substrate_n:1,
      layers:device.layers.map(l=>({n:l.ridge_n,thickness_nm:l.thickness_nm}))})
    return h.layer_W.map((v,i)=>Math.abs(v/h.incident_period_W-ref.fields[i].A))
  }
  const coarse=error(20), fine=error(10)
  check(fine.every((e,i)=>e<0.0003 && e<coarse[i]/3),'layer loss refinement')
}
for (const bad of [{layers:[]},{fill:0.5},{absorption:{...absorption,source:''}},
  {absorption:{...absorption,incident_W_m2:0}},{absorption:{...absorption,center_m:[0,0]}}]) {
  let rejected=false
  try { harmonic({...stack,polarization:'p',...bad}) } catch (e) { rejected=e instanceof RangeError }
  check(rejected,'invalid stack or power specification')
}
