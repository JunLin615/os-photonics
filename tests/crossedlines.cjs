'use strict'
const solve=require('../os_photonics/crossedlines.cjs')
function check(ok,name) { if (!ok) throw Error(name) }
function near(a,b,t=1e-10) { check(Math.abs(a-b)<t,'expected '+b+', got '+a) }
const a=.64,b=.62,rho=Math.hypot(a,b),q=Math.sqrt(1-rho*rho)
const axis=[a,b,q],s=[-b/rho,a/rho,0],p=[q*a/rho,q*b/rho,-rho]
const device={period_nm:875,period_y_nm:560/b,thickness_nm:80,indices:[[1.5,1],[1,1]]}
const request={source:'synthetic',device,lines:[540,560,580,640].map(w=>[w,.001]),
  receiver:{axis,na:.05}}
const diagonal=o=>o.m===1 && o.n===1
// For normal illumination the diagonal order traces a meridian.
const small=solve(request), wide=solve({...request,receiver:{axis,na:.1}})
for (const out of [small,wide]) {
  const {open_nm,aperture_nm}=out.events.find(diagonal)
  const cutoff=560/rho, beta=Math.asin(out.receiver.na)
  near(open_nm[1],cutoff)
  near(aperture_nm[0],cutoff*Math.sin(Math.asin(rho)-beta))
  near(aperture_nm[1],cutoff*Math.sin(Math.asin(rho)+beta))
  check(!out.by_line[3].orders.some(diagonal),'closed diagonal')
  check(out.by_line.every(l=>l.orders.every(o=>!o.accepted || diagonal(o))),'only diagonal collected')
  near(out.detected_W,out.collected_W)
}
check(small.by_line.filter(l=>l.collected_W>0).length===1,'single accepted line')
check(wide.by_line.filter(l=>l.collected_W>0).length===3 && wide.collected_W>3*small.collected_W,
  'spectral isolation lost with larger pupil')

// Direct volume radiation: a weak quarter-cell perturbation has mixed
// Fourier magnitude delta/pi². The meridional s analyzer is constant.
const delta=1e-5
const weak=solve({...request,device:{...device,indices:[[Math.sqrt(1+delta),1],[1,1]]},
  stokes:[1,1,0,0],receiver:{axis,na:.1,analyzer:s}})
for (const l of weak.by_line.slice(0,3)) {
  const z=Math.sqrt(1-(rho*l.wavelength_nm/560)**2),D=2*Math.PI*80/l.wavelength_nm,v=D*(1-z)/2
  const expected=l.incident_W*(D*delta*Math.sin(v)/(2*v*Math.PI**2))**2/z*(b/rho)**2
  near(l.detected_W/expected,1,2e-5)
}

// Orthogonal analyzer powers must sum to the unfiltered response for
// a tilted input, a fixed laboratory pupil and dispersive pixels.
const obs={...request,device:{...device,angle_deg:1,azimuth_deg:70,
  indices:[[{source:'synthetic',samples:[[540,1.4,0],[640,1.6,.05]]},1],[1,1]]},
  stokes:[1,0,0,1]}
const project=analyzer=>solve({...obs,receiver:{axis,na:.15,analyzer}})
const left=project(s),right=project(p)
const edge=left.events.find(diagonal)
check(edge.aperture_nm.length===2,'oblique receiver crossings')
for (const w of edge.aperture_nm) {
  const angle=Math.PI/180,az=70*angle
  const x=Math.sin(angle)*Math.cos(az)+a*w/560
  const y=Math.sin(angle)*Math.sin(az)+b*w/560
  near(a*x+b*y+q*Math.sqrt(1-x*x-y*y),Math.sqrt(1-.15**2))
}
check(left.detected_W>0 && right.detected_W>0,'two polarization projections')
left.by_line.forEach((l,i)=>near((l.detected_W+right.by_line[i].detected_W-l.collected_W)/.001,0))
for (const bad of [{receiver:{axis,analyzer:axis,na:.1}},{lines:[[600,1],[599,2]]},
  {stokes:[1,1,1,0]},{device:{...device,beam:{}}}]) {
  let failed=false
  try {solve({...request,...bad})} catch(e) {failed=e instanceof RangeError}
  check(failed,'invalid channel')
}
