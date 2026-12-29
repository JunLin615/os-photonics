'use strict'
const solve=require('../os_photonics/crossedports.cjs')
const film=require('../os_photonics/filmports.cjs')
const crossed=require('../os_photonics/crossed.cjs')
function check(ok,name) { if (!ok) throw Error(name) }
function near(a,b,t=1e-9) {
  if (Array.isArray(b)) {
    check(a.length===b.length,'shape')
    b.forEach((v,i)=>near(a[i],v,t))
  } else check(Math.abs(a-b)<t,'expected '+b+', got '+a)
}
const port=(side,m,n,polarization,amplitude_sqrt_W)=>({side,m,n,polarization,amplitude_sqrt_W})
const source='synthetic'
const layers=[{n:[1.8,.15],thickness_nm:40},{n:[1.35,.01],thickness_nm:110}]
const plate={wavelength_nm:540,incident_n:1.1,substrate_n:1.5,angle_deg:19}
const device={...plate,period_nm:210,layers:layers.map(({n,thickness_nm})=>({indices:[[n]],thickness_nm}))}
// Compare all four complex entries for each polarization and check the
// outgoing deficit against an independent internal standing-wave flux.
for (const pol of ['p','s']) {
  const amplitudes=[[.8,-.1],[.2,.6]]
  const input=amplitudes.map((a,i)=>port(i?'rear':'front',0,0,pol,a))
  const r=solve({source,device,incident:input})
  const f=film({...plate,polarization:pol,incident:amplitudes,layers})
  const indices=r.ports.flatMap((p,i)=>p.polarization===pol?[i]:[])
  near(indices.map(i=>indices.map(j=>r.S[i][j])),f.S)
  near(r.deficit_W/r.incident_W,f.absorbed_W_m/f.incident_W_m)
  near(r.reference_planes_nm,[0,150])
  check(r.passive_at_1e_8 && r.deficit_W>0 && r.reciprocity_error<1e-9,'lossy pair')
}

// Every tilted vacuum order traverses the slab and both added distances.
const vacuum={period_nm:780,period_y_nm:700,wavelength_nm:560,
  angle_deg:4,azimuth_deg:23,thickness_nm:75,indices:[[1]]}
const v=solve({source,device:vacuum,reference_shift_nm:[38,17]})
near(v.reference_planes_nm,[-38,92])
v.ports.forEach((p,i)=>{
  const phase=2*Math.PI*130*p.q_over_k0/560
  v.ports.forEach((q,j)=>{
    const through=p.side!==q.side && p.m===q.m && p.n===q.n && p.polarization===q.polarization
    near(v.S[j][i],through?[Math.cos(phase),Math.sin(phase)]:[0,0])
  })
})

// Nonseparable asymmetric array. A reverse diagonal wave interferes
// with the transmitted central wave. All outgoing channels retain power.
const pattern={...vacuum,period_nm:900,period_y_nm:820,indices:[[1,2.3],[1,1.4]]}
const r=solve({source,device:pattern,incident:[
  port('front',0,0,'s',[1e-5,0]),port('rear',1,1,'s',[0,1e-5])]})
check(r.ports.length===36 && r.passive_at_1e_8 && r.reciprocity_error<1e-9 &&
  r.unitarity_error<1e-9,'all channels')
near(r.outgoing_W/r.incident_W,1)
const channel=(side,m,n)=>r.ports.findIndex(o=>o.side===side && o.m===m && o.n===n && o.polarization==='s')
const j=channel('rear',0,0),i=channel('front',0,0),l=channel('rear',1,1)
const norm=([x,y])=>x*x+y*y
const detected=norm(r.outgoing[j])*1e12
check(Math.abs(detected-100*(norm(r.S[j][i])+norm(r.S[j][l])))>1,'shared-channel interference')

// Existing same-side coherent solver independently checks port indexing.
const direct=crossed({...pattern,coherent:{source,inputs:[0,1].map(m=>({m,n:m,
  jones:[[0,0],[1,0]],amplitude_sqrt_W:m?[0,1]:[1,0]}))}}).coherent
for (const o of direct.orders) {
  const j=channel(o.side==='T'?'rear':'front',o.m,o.n)
  const sum=[j-1,j].reduce((s,row)=>{
    const [x,y]=r.S[row][i], [a,b]=r.S[row][channel('front',1,1)]
    return s+norm([x-b,y+a])
  },0)
  near(sum,o.power_W)
}
for (const invalid of [{reference_shift_nm:[-1,0]},{incident:[port('front',1,1,'s',[1,0])]},
  {device:{...device,substrate_n:.2}}]) {
  let fail=false
  try {solve({source,device,...invalid})} catch(e) {fail=e instanceof RangeError}
  check(fail,'invalid port request')
}
