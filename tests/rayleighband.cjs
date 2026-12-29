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

// Incident power per solid angle. Compare directly with the Fresnel
// interface integral in cos(theta), no grating or thin-film solver.
const cap={source:'synthetic',device:{period_nm:180,thickness_nm:80,fill:1,
  ridge_n:1.5,groove_n:1,incident_n:1.5,substrate_n:1},lines:[[500,1],[630,2]],
  divergence:{half_angle_deg:50},cone:{axis:[0,0,1],na:0.9},panels:2}
const through=band(cap)
const extent=1-Math.cos(50*Math.PI/180), open=(1-Math.sqrt(1-1/2.25))/extent
const accepted=(1-Math.sqrt(1-0.9**2/2.25))/extent
const zeroth=through.orders.find(o=>o.side==='T')
near(zeroth.open_weight,open)
near(zeroth.accepted_weight,accepted)
near(through.above_critical_R,1-open)
near(through.above_critical_T,0)
near(through.missed,through.T-through.collected)
function fresnel(stop) {
  const count=12000
  let sum=0
  for (let j=0;j<count;j++) {
    const c=1-stop*extent*(j+0.5)/count, t=Math.sqrt(1-2.25*(1-c*c))
    const s=(1.5*c-t)/(1.5*c+t), p=(c-1.5*t)/(c+1.5*t)
    sum+=1-(s*s+p*p)/2
  }
  return stop*sum/count
}
near(through.T,fresnel(open),1e-6)
near(through.collected,fresnel(accepted),1e-6)

// The two lines see different film indices. Verify absolute weighting
// and that taking the line mean commutes with the angular integral.
const dispersive=band({...cap,device:{...cap.device,ridge_n:{source:'synthetic',
  samples:[[500,1.3,0.02],[630,1.7,0.1]]}}})
const [blue,red]=dispersive.by_line
check(Math.abs(red.A-blue.A)>0.02,'line response')
near(dispersive.A,(blue.A+2*red.A)/3)
near(dispersive.R+dispersive.T+dispersive.A,1)

// Above 600 nm the first order is closed at normal incidence but opens
// for part of a 10 degree cone. Split the sparse azimuth grid where orders change.
const line=band({source:'synthetic',device,lines:[[630,1]],receiver_harmonics:[3,4],divergence:{half_angle_deg:10,azimuths:2},
  cone:{axis:[Math.sqrt(3)/2,0,0.5],na:Math.sin(Math.PI/9)}})
check(line.collected>0 && line.orders.every(o=>o.side==='T' && o.m===1 || o.collected===0),
  'receiver selects positive order only')
near(line.collected+line.missed,line.T)
const first=line.orders.find(o=>o.m===1 && o.side==='T')
check(first.power>0 && first.open_weight>0 && first.open_weight<1,'open angular sector')
check(line.status==='unresolved' && line.by_line[0].geometry_error<3e-6 &&
  line.by_line[0].azimuthal.max>0.01,'optical error remains after geometry refinement')
const geometry=line.by_line[0].geometry.find(o=>o.m===1 && o.side==='T')
near(geometry.open,0.30402645,1e-6)
near(first.open_weight,geometry.open,2e-6)
near(first.accepted_weight,geometry.accepted,2e-6)
near(line.by_line[0].segments_deg.reduce((a,b)=>a+b.weight,0),1)
check(line.by_line[0].collection_change>2e-4,'resolve collection sensitivity separately')
const audit=line.by_line[0].receiver_audit
check(audit.evaluations===28 && audit.accepted_nodes===14 && audit.work===15008,'receiver budget')
check(audit.max_balance_norm<1e-10 && audit.steps[1].radial_change<1e-7,'receiver residual')
near(line.receiver_steps[1].collected,line.collected+audit.change_from_base)
near(audit.steps[0].orders[0].collected,line.receiver_steps[0].collected)
near(audit.steps[1].signed_change,audit.steps[1].collected-audit.steps[0].collected)
check(audit.steps.every(s=>s.absolute_change>=Math.abs(s.signed_change)-1e-15),'absolute changes')
for (const invalid of [{receiver_harmonics:[3,3]},{receiver_harmonics:[2,3]},{lines:[[500,0]]},{spectrum:input.spectrum},{divergence:{half_angle_deg:91}},
  {device:{...cap.device,angle_deg:5}},{cone:{axis:[1,0,0],na:0.1}}]) {
  let rejected=false
  try { band({...cap,...invalid}) } catch (e) { rejected=e instanceof RangeError }
  check(rejected,'unsupported cone or lines')
}

// For a matched medium each ray transmits exactly. Obtain the lens area
// from two sectors minus two spherical triangle excesses, independently
// of either numerical method used to integrate receiver coverage.
const rad=Math.PI/180
function receiver(tilt,az,beta,sign=1) {
  return {axis:[Math.sin(tilt*rad)*Math.cos(az*rad),Math.sin(tilt*rad)*Math.sin(az*rad),
    sign*Math.cos(tilt*rad)],na:Math.sin(beta*rad)}
}
const vacuum={source:'synthetic',device:{period_nm:180,thickness_nm:80,fill:1,ridge_n:1,groove_n:1},
  lines:[[500,1]],divergence:{half_angle_deg:30},panels:8}
const [alpha,beta,tilt]=[30,18,20].map(v=>v*rad)
const angle=(a,b,c)=>Math.acos((Math.cos(a)-Math.cos(b)*Math.cos(c))/(Math.sin(b)*Math.sin(c)))
const X=angle(beta,alpha,tilt), Y=angle(alpha,beta,tilt), Z=angle(tilt,alpha,beta)
const fraction=(X*(1-Math.cos(alpha))+Y*(1-Math.cos(beta))-(X+Y+Z-Math.PI))/
  (Math.PI*(1-Math.cos(alpha)))
for (const az of [0,57]) {
  const r=band({...vacuum,cone:receiver(20,az,18)})
  near(r.collected,fraction,1e-7)
  near(r.receiver_fraction,fraction,1e-7)
  near(r.by_line[0].geometry.find(o=>o.side==='T').accepted,fraction,2e-7)
}
near(band({...vacuum,cone:receiver(5,17,12)}).collected,(1-Math.cos(12*rad))/(1-Math.cos(alpha)),1e-7)
near(band({...vacuum,cone:receiver(50,17,10)}).collected,0)
near(band({...vacuum,cone:receiver(15,51,50)}).collected,1)
// On the reflected side, this tilted cone contains all incident directions.
const back=band({...cap,cone:{...receiver(10,64,65,-1),na:1.5*Math.sin(65*rad)}})
near(back.collected,back.R)
near(back.missed,0)
near(back.receiver_fraction,1)

{
  // Independent optical integration for the +1 transmitted lobe. Use
  // Cartesian incident momentum instead of azimuth/radial sectors.
  const conical=require('../os_photonics/conical.cjs')
  const delta=630/600, L=Math.sin(Math.PI/18), coneCos=Math.cos(Math.PI/9)
  const lo=delta-L, hi=Math.sin(4*Math.PI/9)
  const sourceY2=x=>L*L-(x-delta)**2
  const receiverY2=x=>1-x*x-4*(coneCos-x*Math.sqrt(3)/2)**2
  let l=lo, r=hi
  for (let i=0;i<45;i++) {
    const middle=(l+r)/2
    if (sourceY2(middle)<receiverY2(middle)) l=middle
    else r=middle
  }
  const nodes=[-0.906179845938664,-0.538469310105683,0,0.538469310105683,0.906179845938664]
  const weights=[0.236926885056189,0.478628670499366,128/225,0.478628670499366,0.236926885056189]
  function cartesian(nodes,weights,harmonics) {
    let integral=0, coverage=0
    for (const [a,b] of [[lo,l],[l,hi]]) for (let i=0;i<nodes.length;i++) {
      const u=(nodes[i]+1)/2
      const x=a===lo?a+(b-a)*u*u:b-(b-a)*u*u
      const yMax=Math.sqrt(Math.min(sourceY2(x),receiverY2(x)))
      for (let j=0;j<=Math.floor(nodes.length/2);j++) {
        const y=yMax*nodes[j], k=Math.hypot(x-delta,y)
        const w=(j<nodes.length/2-0.5?2:1)*weights[i]*weights[j]*u*(b-a)*yMax/
          (2*Math.PI*(1-Math.cos(Math.PI/18))*Math.sqrt(1-k*k))
        const o=conical({...device,wavelength_nm:630,harmonics,
          angle_deg:Math.asin(k)*180/Math.PI,azimuth_deg:Math.atan2(y,x-delta)*180/Math.PI})
          .orders.find(q=>q.m===1 && q.side==='T')
        coverage+=w
        integral+=w*(o.power[0]+o.power[1])/2
      }
    }
    return {integral,coverage}
  }
  const {integral,coverage}=cartesian(nodes,weights,2)
  // Mirror symmetry in y halves the extra solves. Compare differences
  // on paired nodes so the low-order quadrature bias largely cancels.
  const x3=[-Math.sqrt(3/5),0,Math.sqrt(3/5)], w3=[5/9,8/9,5/9]
  const delta42=cartesian(x3,w3,4).integral-cartesian(x3,w3,2).integral
  near(delta42,audit.change_from_base,3e-7)
  near(coverage,geometry.accepted,1e-6)
  near(integral,line.collected,5e-6)
}
