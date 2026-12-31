'use strict'
const yee=require('../os_photonics/yee2d.cjs')
const film=require('../os_photonics/film.cjs')
const request={wavelength_nm:480,period_nm:320,thickness_nm:80,spacing_nm:40,
  fill:1,ridge:{n:1.4,sigma_S_m:5000},groove:{n:1},cycles:14}
function check(ok) { if (!ok) throw Error('unexpected Yee strip result') }
function diff(a,b) { return Math.hypot(a[0]-b[0],a[1]-b[1]) }
for (const polarization of ['s','p']) {
  const input={...request,polarization,harmonic_check:true}
  const {harmonic,fine,coarse,equivalent_device}=yee(input)
  check(harmonic.finite_window.max_change<1e-8)
  for (const g of [harmonic.lattice,harmonic.continuous_time,harmonic.spatial_coarse])
    check(Math.abs(g.discrete_balance_error)<1e-11 && g.A>0)
  const f=film({polarization,wavelength_nm:480,substrate_n:1,
    layers:[{n:equivalent_device.ridge_n,thickness_nm:80}]})
  for (const key of ['r','t']) {
    const err=g=>diff(g.orders[0][key],f[key])
    check(err(fine)<0.008 && err(coarse)>3*err(fine))
  }
  check(Math.abs(fine.A-f.A)<0.001 && Math.abs(fine.discrete_balance_error)<1e-10)
  check(fine.earliest_boundary_step>fine.steps)
  const air=yee({...input,fill:0})
  const latticePhase=8*Math.asin(Math.PI*20/480)
  check(diff(air.harmonic.continuous_time.orders[0].t,
    [Math.cos(latticePhase),Math.sin(latticePhase)])<1e-12)
  const expected=2*Math.PI*80/480
  check(diff(air.fine.orders[0].t,[Math.cos(expected),Math.sin(expected)])<0.003)
  check(air.fine.R<1e-20 && air.fine.A===0)
}
for (const bad of [{fill:0.3},{angle_deg:90},{angle_deg:-90},{angle_deg:"5"},{courant:0.75},{substrate_n:1.5},
  {ridge:{n:1.4,sigma_S_m:-1}},{period_nm:480}]) {
  let rejected=false
  try { yee({...request,polarization:'s',...bad}) } catch(e) { rejected=e instanceof RangeError }
  check(rejected)
}

// A fictitious boundary in the same conducting material must not alter
// the response. Mixed binary and segmented descriptions share the grid.
for (const polarization of ['s','p']) {
  const {ridge,groove}=request
  const first={ridge,groove,fill:0.5,thickness_nm:40,shift_nm:-80}
  const second={segments:[[160,ridge],[160,groove]],thickness_nm:40}
  const common={period_nm:320,wavelength_nm:480,spacing_nm:40,polarization,cycles:14}
  const split=yee({...common,layers:[first,second],harmonic_check:true})
  const single=yee({...common,...first,thickness_nm:80})
  for (const g of ['fine','coarse']) {
    check(single[g].A===split[g].A)
    check(diff(single[g].orders[0].t,split[g].orders[0].t)===0)
  }
  const transparent=yee({...common,layers:[first,{...second,segments:[[320,groove]]}]})
  check(transparent.fine.layer_absorption[1]===0)
  for (const bad of [{layers:[]},{layers:[first],fill:1},{layers:[{...first,...second}]},
    {layers:[{...second,shift_nm:10}]},{layers:[{...first,thickness_nm:20}]},
    {layers:[{...second,segments:[[280,ridge]]}]}]) {
    let rejected=false
    try { yee({...common,...bad}) } catch(e) { rejected=e instanceof RangeError }
    check(rejected)
  }
}

// Mirror and translate a ridge across the seam. These identities hold
// even in a short record, including for the complex pulse envelopes.
for (const polarization of ['s','p']) {
  const input={...request,period_nm:640,fill:0.5,angle_deg:21,polarization}
  const direct=yee(input).fine
  const mirror=yee({...input,angle_deg:-21}).fine
  const moved=yee({...input,shift_nm:240}).fine
  check(Math.abs(direct.A-mirror.A)<1e-12 && Math.abs(direct.A-moved.A)<1e-12)
  for (const o of direct.orders) for (const key of ['r','t']) {
    const [a,b]=o[key], phase=-2*Math.PI*o.m*240/640
    const c=Math.cos(phase), s=Math.sin(phase)
    check(diff(o[key],mirror.orders.find(p=>p.m===-o.m)[key])<1e-12)
    check(diff([a*c-b*s,b*c+a*s],moved.orders.find(p=>p.m===o.m)[key])<1e-12)
  }
}
