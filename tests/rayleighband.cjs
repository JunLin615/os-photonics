'use strict'
const band=require('../os_photonics/rayleighband.cjs')
const te=require('../os_photonics/grating.cjs')
const tm=require('../os_photonics/tm.cjs')
const film=require('../os_photonics/film.cjs')
const device={period_nm:600,thickness_nm:80,fill:0.5,ridge_n:1.5,groove_n:1}
const input={source:'synthetic',device,spectrum:[[570,1],[630,1]],harmonics:[1,2],atol:0.01}
function check(ok,name) { if (!ok) throw Error(name) }
function near(x,y,t=1e-9) { check(Math.abs(x-y)<t,'expected '+y+', got '+x) }

// An exact cutoff on both ports and the aperture event at 585 nm.
// A narrow feature above threshold remains unresolved on the first grid.
const coarse=band({...input,cone:{axis:[0,0,1],na:0.975}})
check(coarse.cutoffs.length===4 && coarse.aperture.length===2,'events')
near(coarse.bounds_nm[1],585)
near(coarse.bounds_nm[2],600)
near(coarse.mass_error,0)
check(coarse.status==='unresolved' && coarse.quadrature.max>0.02,'underresolved resonance')
const order=coarse.orders.find(o=>o.m===1 && o.side==='T')
near(order.open_weight,0.5)
check(order.collected>0 && order.collected<order.power,'aperture split')
near(coarse.collected,coarse.orders.reduce((v,o)=>v+o.collected,0))

// Independently solve TE and TM near the Rayleigh edge. Compare actual
// order powers on the open side and reflected flux on both sides.
const edge=coarse.cutoffs.find(o=>o.side==='R' && o.m===-1)
for (const p of edge.probes) {
  const [s,t]=[te,tm].map(solve=>solve({...device,wavelength_nm:p.wavelength_nm,harmonics:2,slices:32}))
  near(p.R,(s.R+t.R)/2,3e-5)
  near(p.power,(s.orders[1].R+t.orders[1].R)/2,1e-6)
  check(p.open===(p.wavelength_nm<600),'open side')
  if (!p.open) check(p.power===0 && p.power_over_q===null,'closed side')
}
const [a,b]=edge.probes.filter(o=>o.open)
near(a.power/b.power,2,0.04)
near(a.power_over_q,b.power_over_q,0.004)

const refined=band({...input,panels:2})
check(refined.status==='sampled' && refined.quadrature.max<0.001,'spectral refinement')
near(refined.R,0.14226,0.0002)
near(refined.collected,refined.T)
near(refined.R+refined.T,1)

// Unequal ports, elliptical polarization, angular incidence and triangular
// spectrum. Independent midpoint integration of a homogeneous lossy film.
const layer={thickness_nm:125,n:[1.8,0.05]}
const flat=band({...input,device:{period_nm:200,angle_deg:19,azimuth_deg:38,substrate_n:1.35,
  layers:[{thickness_nm:125,ridge_n:layer.n,groove_n:1,fill:1}]},
  spectrum:[[500,0],[540,2],[620,0]],stokes:[1,0.6,0,0.8]})
let T=0,A=0
for (let j=0;j<240;j++) {
  const w=500+(j+0.5)*0.5
  const weight=(w<540?(w-500)/40:(620-w)/80)/120
  for (const [polarization,f] of [['p',0.8],['s',0.2]]) {
    const v=film({wavelength_nm:w,angle_deg:19,substrate_n:1.35,polarization,layers:[layer]})
    T+=weight*f*v.T
    A+=weight*f*v.A
  }
}
near(flat.T,T,1e-6)
near(flat.layer_A[0],A,1e-6)
near(flat.A,A,1e-6)
for (const bad of [{spectrum:[[600,1],[600,1]]},{spectrum:[[500,0],[600,0]]},
  {harmonics:[1,1]},{device:{...device,period_nm:1800}},{stokes:[1,1,1,0]}]) {
  let rejected=false
  try { band({...input,...bad}) } catch (e) { rejected=e instanceof RangeError }
  check(rejected,'unsafe input')
}
