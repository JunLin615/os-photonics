'use strict'
const pair=require('../os_photonics/angularpair.cjs')
const solve=require('../os_photonics/conical.cjs')
function check(ok,name) { if (!ok) throw Error(name) }
function near(a,b,t=1e-10) {check(Math.abs(a-b)<t,'got '+a+', expected '+b)}
const rad=Math.PI/180, lines_nm=[520,526]
const input={source:'synthetic',device:{period_nm:600,thickness_nm:80,fill:0.5,ridge_n:1.5,groove_n:1},
  lines_nm,powers_mW:[1,0.5],noise_mW:[0.0001,0.0001],divergence:{half_angle_deg:0.55,azimuths:2},
  receivers:lines_nm.map(w=>({axis:[w/600,0,Math.sqrt(1-(w/600)**2)],na:Math.sin(.45*rad)}))}
const r=pair({...input,offsets:[{pointing_y_deg:[0,0.12]}]})
const drift=r.offsets[0]
check(r.unique_settings===3 && drift.optical_status==='sampled','reused nominal receiver')
near(drift.signal_change_mW[0],0)
near(drift.receivers[1].axis[0],Math.sin(Math.asin(526/600)+.12*rad))
near(drift.leakage_fraction[1],0.26640,1e-5)
check(drift.matrix_change[1][0]<-100*drift.sampled_change[1][0],'resolved leakage change')
r.matrix.forEach(([a,b],i)=>near(a*drift.bias_mW[0]+b*drift.bias_mW[1],drift.signal_change_mW[i]))
check(r.optical_status==='sampled' && r.nominal_rank_two,'two sampled responses')
check(r.sensitivity.rank_stable_in_scenario && r.sensitivity.above_error.every(Boolean),'power margin')
near(r.sensitivity.condition_inf,1.921,1e-4)
near(r.leakage_fraction[0],0.12774,1e-5)
near(r.leakage_fraction[1],0.37849,1e-5)

// Independent aperture integral in outgoing direction cosines. At fixed
// y the receiver is an ellipse and the source a shifted disk. The +1
// order is the only one reaching either aperture. Fold y by symmetry.
const L=Math.sin(.55*rad), beta=.45*rad, B=Math.sin(beta)
const nodes=[-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526]
const weights=[.34785484513745385,.6521451548625461,.6521451548625461,.34785484513745385]
for (let i=0;i<2;i++) for (let j=0;j<2;j++) {
  const delta=lines_nm[j]/600
  const [ax,,az]=input.receivers[i].axis
  function range(t) {
    const y=B*Math.sin(t), radius=Math.sqrt(L*L-y*y)
    const x=ax*Math.cos(beta), width=az*B*Math.cos(t)
    return [Math.max(delta-radius,x-width),Math.min(delta+radius,x+width),y]
  }
  let lo=0,hi=Math.PI/2
  for (let k=0;k<48;k++) {
    const t=(lo+hi)/2, [a,b]=range(t)
    if (a<b) lo=t
    else hi=t
  }
  let cover=0, integral=0
  for (let m=0;m<4;m++) {
    const t=lo*(1+nodes[m])/2, [a,b,y]=range(t)
    for (let k=0;k<4;k++) {
      const x=(a+b+nodes[k]*(b-a))/2-delta, rho=Math.hypot(x,y)
      const mass=weights[m]*weights[k]*lo*B*Math.cos(t)*(b-a)/
        (4*Math.PI*(1-Math.cos(.55*rad))*Math.sqrt(1-rho*rho))
      const o=solve({...input.device,wavelength_nm:lines_nm[j],harmonics:2,
        angle_deg:Math.asin(rho)/rad,azimuth_deg:Math.atan2(y,x)/rad})
        .orders.find(q=>q.side==='T' && q.m===1)
      cover+=mass
      integral+=mass*(o.power[0]+o.power[1])/2
    }
  }
  const orders=r.channels[i].lines[j].orders
  check(orders.length===1 && orders[0].m===1 && orders[0].side==='T','isolated +1 order')
  near(cover,orders[0].accepted_weight,3e-6)
  near(integral,r.matrix[i][j],3e-7)
}

// Exhaust the 64 corners of the independent coefficient and noise box.
const worst=[0,0]
for (let mask=0;mask<64;mask++) {
  const sign=k=>mask&(1<<k)?1:-1
  const y=r.signal_mW.map((v,i)=>v+r.noise_mW[i]*sign(i)+
    r.changes[i].reduce((s,e,j)=>s+e*sign(2+2*i+j)*r.powers_mW[j],0))
  r.sensitivity.inverse.forEach(([a,b],i)=>{
    worst[i]=Math.max(worst[i],Math.abs(a*y[0]+b*y[1]-r.powers_mW[i]))
  })
}
worst.forEach((v,i)=>near(v,r.sensitivity.combined_mW[i]))

const matched={...input,device:{...input.device,period_nm:180,fill:1,ridge_n:1},
  receivers:Array(2).fill({axis:[0,0,1],na:1})}
const same=pair(matched)
check(!same.nominal_rank_two && same.sensitivity===null,'no spectral information')
near(same.signal_mW[0],1.5)
near(same.leakage_fraction[1],2/3)
for (const invalid of [{powers_mW:[1,-1]},{lines_nm:[520,520]},{noise_mW:[0]},{receivers:[{}]}]) {
  let rejected=false
  try { pair({...input,...invalid}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected,'invalid observation')
}

// Independent near-normal Airy limit. Shift the actual wavelength in
// both propagation phase and a linear synthetic material table.
const slab={...matched,divergence:{half_angle_deg:0.001},
  device:{...matched.device,thickness_nm:175,ridge_n:{source:'synthetic',
    samples:[[510,1.4,0],[530,1.6,0]]}},
  receivers:[{axis:[0,0,1],na:1},{axis:[0,0,-1],na:1}],
  offsets:[{wavelength_nm:0.6},{wavelength_nm:[-0.2,0.6]}]}
for (const run of pair(slab).offsets) {
  run.lines_nm.forEach((w,j)=>{
    const n=1.4+(w-510)/100
    const T=1/(1+(((n*n-1)/(2*n))*Math.sin(2*Math.PI*n*175/w))**2)
    near(run.matrix[0][j],T,1e-8)
    near(run.matrix[1][j],1-T,1e-8)
  })
}
const shifted=pair({...matched,receivers:[{axis:[0,0,1],na:Math.sin(.8*rad)},
  {axis:[0,0,1],na:Math.sin(.8*rad)}],offsets:[{pointing_y_deg:[2,0]}]}).offsets[0]
near(shifted.signal_mW[0],0)
near(shifted.signal_mW[1],1.5)
check(shifted.bias_mW===null && shifted.leakage_change[0]===null,'rank and dark aperture')
for (const offset of [{wavelength_nm:[8,0]},{pointing_y_deg:90},{pitch:0.5},{pointing_y_deg:[1]}]) {
  let rejected=false
  try { pair({...matched,offsets:[offset]}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected,'offset validation')
}
