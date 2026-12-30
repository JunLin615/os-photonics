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

// Matched vacuum: minimal rotation takes p to lab x at azimuth 0.
// A 45-degree azimuth with U=-1 is also pure laboratory x. Equal
// wavelengths can have different directions and independent polarization.
{
  const device={period_nm:180,thickness_nm:70,indices:[[1]]}
  const receiver={axis:[0,0,1],analyzer:[1,0,0],na:.15}
  const detector={source:'synthetic',qe_bands:[
    [[500,.2,.4],[600,.6,.8]],[[700,.9,.9],[750,.8,.8]]]}
  const ray=(w,t,a,s)=>({wavelength_nm:w,incident_W:1e-6,angle_deg:t,azimuth_deg:a,stokes:s})
  const p=[1,1,0,0]
  const rays=[ray(550,5,0,p),ray(550,5,0,[1,-1,0,0]),ray(650,12,0,p),
    ray(700,0,45,[1,0,-1,0]),ray(650,0,0,[1,0,0,1])]
  const request={source:'synthetic',device,receiver,rays,detector}
  const r=solve(request)
  const scale=1e-15/(6.62607015e-34*299792458)
  const bounds=[scale*(550*.4+700*.9),scale*(550*.6+700*.9+650*.5)]
  ;[1,0,0,1,.5].forEach((v,i)=>near(r.by_ray[i].detected_W*1e6,v))
  near(r.detector.photons_s/(scale*(550+700+650*.5)),1)
  bounds.forEach((v,i)=>near(r.detector.bounds_e_s[i]/v,1))
  check(r.detector.status==='incomplete' && r.by_ray[4].detector.band_index===null,
    'a calibration gap cannot be interpolated')
  near(r.detector.uncovered_W,5e-7,1e-15)
  const flat=solve({source:'synthetic',device,receiver,detector,lines:[[500,1e-6]]})
  check(flat.detector.status==='covered','covered calibration endpoint')
  near(flat.detector.bounds_e_s[0]/(scale*50),1)
  for (const change of [{lines:[[500,1]]},{rays:[ray(500,0,0,[1,1,1,0])]},
    {detector:{...detector,qe_bands:[[[500,.1,1.1],[600,0,1]]]}}]) {
    let rejected=false
    try { solve({...request,...change}) } catch(e) { rejected=e instanceof RangeError }
    check(rejected,'invalid angular rays or calibration')
  }
}

// Almost equal total power can hide a detector threshold crossing.
// Independent holdout: solve the four endpoint calibration curves by
// direct interpolation at each line, with no knot aggregation.
{
  const x={source:'synthetic',device:{period_nm:720,period_y_nm:480,thickness_nm:90,
    indices:[[2.3,1],[1,1]]},receiver:{axis:[0,0,1],na:.3},lines:[[515,1e-6],[585,2.85e-6]],
    detector:{source:'synthetic',qe_bands:[[[500,.15,.17],[600,.8,.82]]]},
    compare_detector:{harmonics:2,atol_e_s:1e11,minimum_e_s:4.4e12}}
  const y=solve(x),r=y.refinement
  check(r.absolute_sum_W>3e-7 && Math.abs(r.delta_W)<2e-10,'spectral cancellation')
  check(r.coarse==='meets' && r.fine==='below' && r.status==='unresolved',
    'threshold changes across supports')
  const extrema=[]
  for (const blue of [.15,.17]) for (const red of [.8,.82]) {
    let low=0,high=0
    for (const [i,line] of y.by_line.entries()) {
      const w=line.wavelength_nm
      const qe=((600-w)*blue+(w-500)*red)/100
      const perW=qe*w*1e-9/(6.62607015e-34*299792458)
      low+=perW*line.detected_W
      high+=perW*(line.detected_W+r.changes[i].detected_W)
    }
    extrema.push(high-low)
  }
  near(r.delta_bounds_e_s[0]/Math.min(...extrema),1)
  near(r.delta_bounds_e_s[1]/Math.max(...extrema),1)
  check(r.worst_e_s<y.detector.bounds_e_s[1]-r.detector.bounds_e_s[0],
    'a single detector curve excludes independent calibration extremes')
}

// Optional installed replay of the public JSON. Read data only, and
// isolate the interpreter from the checkout.
if (typeof process!=='undefined' && process.argv.includes('--installed-rays')) {
  const fs=require('node:fs'),path=require('node:path')
  const doc=fs.readFileSync(path.join(__dirname,'../docs/crossedlines.md'),'utf8')
  const payload=doc.split('<!-- installed-rays -->')[1].split('```json')[1].split('```')[0]
  const code='import json,sys,os_photonics\n'+
    'print(json.dumps(os_photonics.solve(json.load(sys.stdin))["result"]["detector"]))'
  const text=require('node:child_process').execFileSync(process.env.PYTHON||'python3',
    ['-I','-c',code],{cwd:require('node:os').tmpdir(),input:payload,encoding:'utf8'})
  const result=JSON.parse(text)
  check(result.status==='incomplete','installed QE gap')
  near(result.uncovered_W,14.37073547e-9,1e-15)
  near(result.bounds_e_s[1]/86775040055.58,1,1e-8)
}
