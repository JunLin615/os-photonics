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

// Finite width on both sides of a diagonal Rayleigh opening and an
// aperture edge. Reparameterize the optical integral by grazing angle.
{
  const crossed=require('../os_photonics/crossed.cjs')
  const tilt=86*Math.PI/180
  const receiver={axis:[a*Math.sin(tilt)/rho,b*Math.sin(tilt)/rho,Math.cos(tilt)],
    na:Math.sin(4.5*Math.PI/180)}
  const band={source:'synthetic',device,receiver,spectrum_W_nm:[[620,5e-5],[640,5e-5]],atol_W:1e-9}
  const center=solve({source:'synthetic',device,receiver,lines:[[630,.001]]})
  const first=solve(band),second=solve({...band,panels:2})
  check(center.detected_W===0 && second.detected_W>1.4e-6,'center misses finite band')
  check(first.detector_status==='unresolved' && second.detector_status==='sampled' &&
    second.quadrature_status==='unresolved','separate receiver and total quadrature checks')
  const tmax=8.5*Math.PI/180,cut=560/Math.hypot(.64,.62)
  const x=[-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526]
  const weights=[.34785484513745385,.6521451548625461,.6521451548625461,.34785484513745385]
  let reference=0
  for(let j=0;j<4;j++) for(let i=0;i<4;i++){
    const t=tmax*(j+(x[i]+1)/2)/4
    const o=crossed({...device,wavelength_nm:cut*Math.cos(t)}).orders.find(q=>q.m===1&&q.n===1&&q.side==='T')
    reference+=weights[i]*cut*Math.sin(t)*tmax/8*5e-5*(o.power[0]+o.power[1])/2
  }
  near(second.detected_W,reference,5e-13)
  near(second.incident_W,.001,1e-15)
  const diag=second.orders.find(diagonal)
  near(diag.open_incident_W,5e-5*(cut-620),1e-15)
  near(diag.accepted_incident_W,5e-5*cut*(1-Math.cos(tmax)),1e-15)
  // Matched medium, triangular spectrum and a material interpolation
  // knot. All incident power reaches the detector.
  const flat=solve({...band,device:{...device,period_nm:150,period_y_nm:180,
    indices:[[{source:'synthetic',samples:[[620,1,0],[629,1,0],[640,1,0]]}]]},
    spectrum_W_nm:[[620,0],[633,.0001],[640,0]],receiver:{axis:[0,0,1],na:.1}})
  check(flat.bounds_nm.includes(629) && flat.bounds_nm.includes(633),'resolve material and density knots')
  near(flat.detected_W,.001,1e-13)
  for (const bad of [{lines:[[630,.001]]},{panels:0},{atol_W:0},{spectrum_W_nm:[[620,0],[640,0]]}]) {
    let rejected=false
    try {solve({...band,...bad})} catch(e) {rejected=e instanceof RangeError}
    check(rejected,'invalid finite spectrum')
  }
}
