'use strict'
const crossed=require('../os_photonics/crossed.cjs')
const film=require('../os_photonics/film.cjs')
const conical=require('../os_photonics/conical.cjs')
const lattice=require('../os_photonics/lattice.cjs')
const find=(g,m,n,side)=>g.orders.find(o=>o.m===m && o.n===n && o.side===side)
function check(v,label) { if (!v) throw Error(label) }
function near(a,b,tol=2e-9) {
  if (Array.isArray(b)) {
    check(a.length===b.length,'shape')
    b.forEach((v,i)=>near(a[i],v,tol))
  } else check(Math.abs(a-b)<tol,'expected '+b+', got '+a)
}

if (typeof process!=='undefined' && process.argv.includes('--edge-curl')) {
  edgeCurlStudy()
  return
}
if (typeof process!=='undefined' && process.argv.includes('--edge-receiver')) {
  edgeStudy()
  return
}
if (typeof process!=='undefined' && process.argv.includes('--mirror-receiver')) {
  mirrorStudy()
  return
}

// Keep the directional holdout independent of the default suite.
if (typeof process!=='undefined' && process.argv.includes('--evanescent-receiver')) {
  evanescentStudy()
  return
}
if (typeof process!=='undefined' && process.argv.includes('--stencil-receiver')) {
  stencilStudy()
  return
}

// Static 2D duality and fourfold symmetry set epsilon_eff=sqrt(1*9).
// Compare a small finite period to that limiting slab, allowing corner
// truncation and finite-period corrections. Check each polarization.
const checker={wavelength_nm:600,period_nm:4,thickness_nm:90,indices:[[1,3],[3,1]]}
const ref=film({wavelength_nm:600,substrate_n:1,polarization:'s',
  layers:[{n:Math.sqrt(3),thickness_nm:90}]})
const direct=lattice({...checker,harmonics:1,slices:48})
const first=crossed(checker), second=crossed({...checker,harmonics:2})
for (const j of [0,1]) {
  const e=Math.abs(second.R[j]-ref.R)
  check(e<0.03 && e<Math.abs(first.R[j]-ref.R) &&
    Math.abs(first.R[j]-ref.R)<Math.abs(direct.R-ref.R),'checkerboard limit')
  near(second.A[j],0,1e-7)
  near(find(second,0,0,'T').jones[j][1-j],[0,0],1e-7)
}

// Lossy y-invariant reduction at conical incidence, same Fourier cutoff.
const stripe={wavelength_nm:600,period_nm:900,angle_deg:25,azimuth_deg:55,
  thickness_nm:140,harmonics:1}
const ridge=[1.5,0.03]
const expected=conical({...stripe,fill:0.5,ridge_n:ridge,groove_n:1,shift_nm:70})
const actual=crossed({...stripe,indices:[[1,ridge,ridge,1]],period_y_nm:250,shift_x_nm:70})
for (const o of expected.orders) near(find(actual,o.m,0,o.side).jones,o.jones)
near(actual.A,expected.A)
check(actual.minimum_loss>0,'passivity of lossy stripe')

// Nonseparable L pixel. Specular reciprocity in the local right-handed
// frame changes the cross-term sign for reflection. z symmetry maps the
// reverse transmission back to the same front-driven model.
const pattern={wavelength_nm:600,period_nm:500,period_y_nm:435,angle_deg:19,
  azimuth_deg:31,thickness_nm:80,indices:[[1,2.4,1],[1,2.4,2.4],[1,1,1]]}
const forward=crossed(pattern), reverse=crossed({...pattern,angle_deg:-19})
const smaller=crossed({...pattern,extra_doublings:1})
check(Math.hypot(...find(forward,0,0,'T').jones[0][1])>0.04,'missing conversion')
for (const side of ['R','T']) {
  const a=find(forward,0,0,side).jones, b=find(reverse,0,0,side).jones
  for (let i=0;i<2;i++) for (let j=0;j<2;j++)
    near(a[i][j],b[j][i].map(v=>side==='R' && i!==j?-v:v))
}
for (const o of forward.orders) near(o.jones,find(smaller,o.m,o.n,o.side).jones)
near(forward.A,[0,0])

// Rotate by +90 degrees and exchange unequal periods, including lossy
// pixels and both shift coordinates. Check every propagating order.
const both={...pattern,period_nm:740,period_y_nm:700,indices:[[1,ridge,1],[1,1.7,ridge]],
  shift_x_nm:73,shift_y_nm:-50}
const rotated=crossed({...both,period_nm:700,period_y_nm:740,azimuth_deg:121,
  shift_x_nm:50,shift_y_nm:73,indices:[[1,1],[1.7,ridge],[ridge,1]]})
const two=crossed(both)
check(two.orders.some(o=>o.m!==0 && o.n!==0),'missing mixed order')
for (const o of two.orders) near(o.jones,find(rotated,-o.n,o.m,o.side).jones)
near(two.A,rotated.A)
for (const bad of [{indices:[[1],[1,2]]},{harmonics:0},{period_nm:3000},
  {period_nm:600,angle_deg:0},{indices:[[[1,-0.1]]]}]) {
  let rejected=false
  try { crossed({...pattern,...bad}) } catch (e) { rejected=e instanceof RangeError }
  check(rejected,'invalid geometry or missing orders')
}

// Recompute heating from physical E, checking both walls and independent
// perturbations of Fourier truncation and quadrature on an absorbing L.
const nearfield={source:'synthetic',incident_W_m2:1000,probes:[
  {x_nm:80,y_nm:-68},{x_nm:0,y_nm:0},
  {x_nm:500/6,y_nm:-100,x_side:'-'},{x_nm:500/6,y_nm:-100,x_side:'+'},
  {x_nm:100,y_nm:-72.5,y_side:'-'},{x_nm:100,y_nm:-72.5,y_side:'+'}]}
const index=[2.4,0.1], patterned={...pattern,indices:[[1,index,1],[1,index,index],[1,1,1]]}
const partition={x_nm:[-250,60,110,250],y_nm:[-217.5,-95,-45,217.5]}
const volume={origin_m:[0,0,0],atol:0.01}
const audit=crossed({...patterned,nearfield:{...nearfield,partition,volume,compare_harmonics:2}}).nearfield
const fine=crossed({...patterned,nearfield:{...nearfield,subpixels:8,z_intervals:16}}).nearfield
check(Math.abs(fine.volume_error)<Math.abs(audit.volume_error)/3 &&
  Math.abs(fine.operator_error)<Math.abs(audit.operator_error)/8,'volume and operator convergence')
check(audit.nearest_grid_corner_nm[0]<6 && audit.refinement.pixel_l1_change>0.03 &&
  audit.refinement.change[4][0].generation_change_W_m3>2e9,'unresolved corner sensitivity')
near(audit.pixel_A.flat().reduce((a,b)=>a+b,0),audit.volume_A)
near(audit.pixel_W.flat().reduce((a,b)=>a+b,0)/audit.incident_cell_W,audit.volume_A)
check(audit.pixel_W[0][2]===0,'lossless pixel')
const [corner,,left,right,below,above]=audit.planes[4].points
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const eps=mul(index,index)
near(mul(eps,left.E_V_m[0]),right.E_V_m[0])
near(mul(eps,above.E_V_m[1]),below.E_V_m[1])
near(left.H_A_m,right.H_A_m)
near(below.H_A_m,above.H_A_m)
near(corner.generation_W_m3/(Math.hypot(...corner.E_V_m.flat())**2),
  Math.PI*eps[1]/(600e-9*376.730313668),1e-8)

// A tilted stripe has no y diffraction. Compare internal vector samples to
// the 1D solver with a different propagator and an elliptic drive.
const state={source:'synthetic',incident_W_m2:1200,jones:[Math.SQRT1_2,[0,Math.SQRT1_2]],
  probes:[{x_nm:100,y_nm:35}]}
const one=conical({...stripe,fill:0.5,ridge_n:ridge,groove_n:1,shift_nm:70,nearfield:state})
const equivalent=crossed({...stripe,indices:[[1,ridge,ridge,1]],period_y_nm:250,
  shift_x_nm:70,nearfield:state}).nearfield
const refField=one.nearfield.layers[0].planes[3].points[0], testField=equivalent.planes[3].points[0]
near(testField.E_V_m,refField.E_V_m,1e-7)
near(testField.H_A_m,refField.H_A_m)
near(equivalent.flux_A,one.nearfield.layers[0].flux_A)
near(equivalent.operator_A,equivalent.flux_A,0.00002)

for (const invalid of [{probes:[{x_nm:500/6,y_nm:-72.5,x_side:'-',y_side:'+'}]},
  {probes:[{x_nm:500/6,y_nm:0}]},{jones:[1,1]},{subpixels:5},{incident_W_m2:0}]) {
  let rejected=false
  try { crossed({...patterned,nearfield:{...nearfield,...invalid}}) }
  catch (e) { rejected=e instanceof RangeError }
  check(rejected,'invalid near field')
}

// The central box straddles the L corner. Its lossy area is exactly
// 50² - (110-500/6)(95-435/6) = 1900 nm². In the weak absorption
// limit the unit incident wave is undisturbed at leading order.
const probe={source:'synthetic',incident_W_m2:1000,partition}
const small=1e-6
const weak=crossed({...patterned,indices:patterned.indices.map(row=>
  row.map(n=>n===index?[1,small]:1)),nearfield:probe}).nearfield.partition
const limit=4*Math.PI*80/(600*Math.cos(19*Math.PI/180))*1900/(500*435)
near(weak.A[1][1]/small,limit,3e-8)

const area=audit.partition, higher=audit.refinement.partition
near(area.operator_error,0,1e-12)
near(area.sample_error,0,1e-12)
near(higher.operator_error,0,1e-12)
check(area.A[0][2]===0 && higher.A[0][2]===0,'nonabsorbing region')
const refined=crossed({...patterned,nearfield:{...probe,subpixels:8}}).nearfield.partition
near(refined.A,area.A,1e-13)
check(refined.xy_error.l1<area.xy_error.l1/3,'lateral midpoint integration')
check(higher.harmonic_change.delta[1][1]>0.001 &&
  Math.abs(area.xy_error.delta[1][1])<0.0001 &&
  Math.abs(area.z_change.delta[1][1])<2e-6,'corner-area truncation dominates')

// Clip the exported volume independently in SI, including fractional
// thermal cells at the sides of the box. Do not alter its existing gate.
const {origin_m,spacing_m,shape,generation_W_m3}=audit.heat.grid
function overlap(i,axis,lo,hi) {
  const a=origin_m[axis]+i*spacing_m[axis]
  return Math.max(0,Math.min(a+spacing_m[axis],hi*1e-9)-Math.max(a,lo*1e-9))
}
const watts=generation_W_m3.reduce((s,q,k)=>s+q*spacing_m[2]*
  overlap(k%shape[0],0,60,110)*overlap(Math.floor(k/shape[0])%shape[1],1,-95,-45),0)
near(watts/audit.incident_cell_W,area.sampled_A[1][1],1e-13)
near(area.power_W[1][1]/audit.incident_cell_W,area.A[1][1],1e-13)

// Co-translate pattern and partition through two seams and offset the
// arbitrary partition origin by another period. All absorbed powers repeat.
const moved=crossed({...patterned,shift_x_nm:320,shift_y_nm:-240,
  nearfield:{...probe,partition:{x_nm:partition.x_nm.map(x=>x+820),
    y_nm:partition.y_nm.map(y=>y-675)}}}).nearfield.partition
near(moved.A,area.A,1e-11)
near(moved.sampled_A,area.sampled_A,1e-11)
for (const bad of [[-250,0,0,250],[0,400]]) {
  let rejected=false
  try { crossed({...patterned,nearfield:{...probe,partition:{...partition,x_nm:bad}}}) }
  catch (e) { rejected=e instanceof RangeError }
  check(rejected,'overlap or incomplete period')
}

// Interface control. For a fine-period binary stripe, normal D continuity
// gives harmonic epsilon in x, while tangential E gives arithmetic in y.
const smallPeriod=crossed({wavelength_nm:600,period_nm:8,thickness_nm:90,
  indices:[[1,3,3,1]],staggered_grid:[4,1]})
const limiting=[1.8,5].map(e=>film({wavelength_nm:600,polarization:'s',substrate_n:1,
  layers:[{n:Math.sqrt(e),thickness_nm:90}]}).R)
for (const model of [smallPeriod,smallPeriod.staggered]) near(model.R,limiting,0.0012)
check(Math.abs(smallPeriod.staggered.R[0]-limiting[1])>0.29,'TM wall rule')

// Independent block solve on a fully discrete Yee grid. Here only the
// axial discretization differs, since the transverse stencils coincide.
const harmonic=require('../os_photonics/harmonic.cjs')
function gap(h) {
  const scalar=harmonic({period_nm:360,wavelength_nm:600,thickness_nm:90,spacing_nm:h,
    polarization:'p',fill:0.5,groove:{n:1},ridge:{n:2.4,sigma_S_m:13000}})
  const material=scalar.equivalent_device.ridge_n
  const staggered=crossed({period_nm:360,wavelength_nm:600,thickness_nm:90,
    indices:[[1,material,material,1]],staggered_grid:[360/h,1]}).staggered
  const r=find(staggered,0,0,'R').jones[0][0]
  // harmonic reports fixed tangential Ex, whose reflected p sign flips.
  return [Math.hypot(...scalar.orders[0].r.map((v,i)=>v+r[i])),Math.abs(scalar.A-staggered.A[0])]
}
const largeGap=gap(30), smallGap=gap(15)
check(smallGap[0]<0.005 && smallGap[1]<0.002 &&
  smallGap.every((v,i)=>v<largeGap[i]/3),'axial grid error in TM stripe')

// A coarse independent transverse grid can expose unresolved structure,
// even with the same number of retained Fourier and grid unknowns.
const coarseL=crossed({...patterned,staggered_grid:[3,3]})
check(coarseL.staggered.max_direction_change>0.2 &&
  Math.abs(coarseL.staggered.A[1]-coarseL.A[1])>0.08,'coarse L mismatch')
const turned=crossed({...patterned,period_nm:435,period_y_nm:500,azimuth_deg:121,
  indices:[[1,1,1],[1,index,index],[1,index,1]],staggered_grid:[3,3]})
near(turned.staggered.A,coarseL.staggered.A)
for (const o of coarseL.staggered.orders)
  near(o.jones,find(turned.staggered,-o.n,o.m,o.side).jones)

// Homogeneous plate at the lattice's effective incident angle.
const slab=crossed({...pattern,indices:[[index]],staggered_grid:[3,3]})
const effective=Math.acos(slab.staggered.incident.direction[2])*180/Math.PI
for (const [j,polarization] of ['p','s'].entries()) {
  const r=film({angle_deg:effective,wavelength_nm:600,substrate_n:1,polarization,
    layers:[{thickness_nm:80,n:index}]})
  near(slab.staggered.A[j],r.A)
  near(slab.staggered.R[j],r.R)
}
for (const staggered_grid of [[4,3],[9,9],[0,3],null]) {
  let rejected=false
  try { crossed({...pattern,staggered_grid}) } catch (e) { rejected=e instanceof RangeError }
  check(rejected,'misaligned or invalid transverse mesh')
}

const diagnostic=crossed({...patterned,staggered_grid:[3,3],staggered_audit:true}).staggered.audit
check(diagnostic.A.interaction[0]<-.2,'large nonadditive absorption shift')
for(const k of ['R','T','A']){
  const v=diagnostic[k]
  near(v.support_delta,[0,0])
  near(v.full,v.reference.map((x,i)=>x+v.curl_delta[i]+v.sites_delta[i]+v.interaction[i]))
}
const uniformAudit=crossed({...pattern,indices:[[index]],staggered_grid:[4,3],
  staggered_audit:true}).staggered.audit
for(const k of ['R','T','A']){
  const v=uniformAudit[k]
  near(v.reference,v.sites_only)
  near(v.curl_only,v.full)
  near(v.support_delta,[0,0])
}

// A single filled quadrant has |epsilon_11|=contrast/pi². In the
// first Born limit the transverse radiation projector couples both
// coordinates. The U reversal would be invisible for axial orders.
{
  const a=.64, b=.62, q=Math.sqrt(1-a*a-b*b), contrast=1e-5
  const plate={wavelength_nm:560,period_nm:560/a,period_y_nm:560/b,thickness_nm:80,
    indices:[[Math.sqrt(1+contrast),1],[1,1]]}
  for (const sign of [1,-1]) for (const U of [1,-1]) {
    const axis=[a,b,sign*q], stokes=[1,0,U,0]
    const r=crossed({...plate,receiver:{axis,na:.03,stokes}}).receiver
    const kd=2*Math.PI*80/560, v=kd*(1-sign*q)/2
    const expected=(kd*contrast*Math.sin(v)/(2*v*Math.PI**2))**2*(1-(a+U*b)**2/2)/q
    near(r.collected/expected,1,1e-5)
    const active=r.orders.filter(o=>o.accepted)
    check(active.length===1 && active[0].m===1 && active[0].n===1,'diagonal only')
  }

  const receiver={axis:[a,b,q],na:.03,compare_harmonics:2}
  const sample=crossed({...plate,indices:[[1.5,1],[1,1]],receiver,staggered_grid:[6,6]})
  const {collected,missed,refinement,staggered:g}=sample.receiver
  near(collected+missed,(sample.T[0]+sample.T[1])/2)
  check(collected>.002 && refinement.absolute_power_change<1e-5,'retained diagonal')
  check(g.collected===0 && g.switches.length===1 && g.direction_delta<-.001,'displaced diagonal')
  near(g.collected,collected+g.power_delta+g.direction_delta)
  const scale=Math.sin(Math.PI/6)/(Math.PI/6)
  const separation=Math.asin(Math.hypot(a,b))-Math.asin(scale*Math.hypot(a,b))
  near(g.switches[0].margin_rad,Math.asin(receiver.na)-separation)

  // Coherent elliptic input checks the V sign without an unpolarized trace.
  const v=crossed({...plate,angle_deg:2,azimuth_deg:21,indices:[[1.5,1],[1.2,1]],
    receiver:{axis:[a,b,q],na:.2,stokes:[1,0,0,1]}})
  const diag=find(v,1,1,'T').jones
  const circular=sign=>diag.reduce((s,[[x,y],[u,t]])=>s+((x-sign*t)**2+(y+sign*u)**2)/2,0)
  near(v.receiver.collected,circular(1))
  check(Math.abs(circular(1)-circular(-1))>1e-6,'helicity-sensitive test')
}

// Exact composition at a fictitious cut through a lossy, shifted L.
{
  const geom={wavelength_nm:600,period_nm:500,period_y_nm:435,angle_deg:19,azimuth_deg:31}
  const fill={indices:[[1,[2.4,.05],1],[1,[2.4,.05],2.4],[1,1,1]],shift_x_nm:27,shift_y_nm:-14}
  const flat=crossed({...geom,...fill,thickness_nm:80})
  const split=crossed({...geom,layers:[{...fill,thickness_nm:31},{...fill,thickness_nm:49}]})
  split.orders.forEach(o=>near(o.jones,find(flat,o.m,o.n,o.side).jones))
  near(split.loss,flat.loss)
  near(split.layer_balance_norm,0)
  check(split.layer_absorption.every(v=>v.every(x=>x>0)),'loss on both sides of cut')

  // Scalar Airy recursion in asymmetric half spaces, both input columns.
  const layers=[{n:[1.8,.07],thickness_nm:62},{n:1.2,thickness_nm:41},{n:[2,.04],thickness_nm:78}]
  const plate={...geom,period_nm:220,period_y_nm:240,incident_n:1.1,substrate_n:1.5}
  const stack=crossed({...plate,layers:layers.map(({n,thickness_nm})=>({indices:[[n]],thickness_nm}))})
  for (const [j,polarization] of ['p','s'].entries()) {
    const f=film({...plate,layers,polarization})
    near(stack.R[j],f.R)
    near(stack.T[j],f.T)
    near(stack.layer_absorption.map(v=>v[j]),f.fields.map(l=>l.A))
  }
  for (const invalid of [{layers:[]},{layers:[{...fill,thickness_nm:1}],indices:[[1]]},
    {layers:[{...fill,thickness_nm:1}],nearfield:{}},
    {staggered_grid:[3,3],layers:[{...fill,thickness_nm:10},{...fill,shift_x_nm:0,thickness_nm:10}]}]) {
    let rejected=false
    try { crossed({...geom,...invalid}) } catch(e) { rejected=e instanceof RangeError }
    check(rejected,'ambiguous or unregistered stack')
  }
}

// Independent first Born interference of two separated filled quadrants.
// Both transverse offsets and the axial phase enter the mixed (1,1) order.
{
  const a=.64,b=.62,q=Math.sqrt(1-a*a-b*b)
  const geom={wavelength_nm:560,period_nm:560/a,period_y_nm:560/b}
  const pixel={thickness_nm:40,indices:[[Math.sqrt(1+1e-5),1],[1,1]]}
  const shift={shift_x_nm:geom.period_nm/5,shift_y_nm:geom.period_y_nm/9}
  const one=crossed({...geom,...pixel})
  const two=crossed({...geom,layers:[pixel,{indices:[[1]],thickness_nm:130},{...pixel,...shift}]})
  for (const [side,sign] of [['R',-1],['T',1]]) {
    const phase=2*Math.PI*((1-sign*q)*170/560-1/5-1/9)
    for (const j of [0,1])
      near(find(two,1,1,side).power[j]/find(one,1,1,side).power[j],2+2*Math.cos(phase),1e-4)
  }
}

// Signed complex tangential fields at a real lossy planar interface.
// The scalar film uses unit tangential p incidence. Scale by cos(theta).
{
  const layers=[{n:[1.6,.04],thickness_nm:47},{n:[2,.08],thickness_nm:53}]
  const input={wavelength_nm:560,period_nm:210,angle_deg:24,substrate_n:1.3}
  const f=film({...input,polarization:'p',layers})
  const out=crossed({...input,layers:layers.map(({n,thickness_nm})=>({indices:[[n]],thickness_nm})),
    nearfield:{source:'synthetic',incident_W_m2:50,probes:[{x_nm:0,y_nm:0}],
      subpixels:2,z_intervals:16,volume:{origin_m:[0,0,0],atol:.001}}}).nearfield
  const [a,b]=out.layers
  const expected=f.fields[0].forward_right.map((x,i)=>
    (x+f.fields[0].backward_right[i])*Math.cos(24*Math.PI/180))
  const at=a.planes.at(-1).points[0]
  near(at.E_V_m[0].map(v=>v/a.incident_E_V_m),expected)
  near(out.interfaces[0].points[0].tangential_E_gap_V_m,0,1e-7)
  near(out.interfaces[0].points[0].tangential_H_gap_A_m,0,1e-8)
  near(b.heat.grid.origin_m[2],47e-9,1e-18)
  near(b.planes[0].z_nm,47)
  near(b.planes.at(-1).z_nm,100)
  near(out.layers.map(l=>l.volume_A),f.fields.map(v=>v.A),1e-6)
  near(out.layers.map(l=>l.flux_A),f.fields.map(v=>v.A))
  near(out.flux_error,0)
}

// A fictitious interface must reproduce the full slab without introducing
// any extra phase in the probes, including both complex drive columns.
{
  const geom={period_nm:450,period_y_nm:390,wavelength_nm:550,angle_deg:12,azimuth_deg:13}
  const layer={indices:[[[1.7,.03],1],[1,1.2]],thickness_nm:33,shift_x_nm:14}
  const spec={source:'synthetic',incident_W_m2:500,probes:[{x_nm:20,y_nm:10}],
    jones:[[.6,0],[0,.8]],z_intervals:4}
  const full=crossed({...geom,...layer,thickness_nm:66,nearfield:{...spec,z_intervals:8}}).nearfield
  const halves=crossed({...geom,layers:[layer,layer],nearfield:spec}).nearfield
  near(halves.volume_A,full.volume_A)
  near(halves.operator_A,full.operator_A)
  halves.layers.forEach((field,i)=>field.planes.forEach((plane,j)=>{
    const ref=full.planes[4*i+j]
    near(plane.points[0].E_V_m,ref.points[0].E_V_m,1e-7)
    near(plane.points[0].H_A_m,ref.points[0].H_A_m)
  }))
}

// True two-axis, shifted stack. Compare sampled loss with beat integrals,
// and retain the one-sided electric reconstruction residual.
{
  const py=560/.62
  const geom={wavelength_nm:560,period_nm:875,period_y_nm:py,
    layers:[{indices:[[1.5,1],[1,1]],thickness_nm:60},
      {indices:[[1,[1.7,.02]],[1,1.1]],shift_x_nm:50,shift_y_nm:-90,thickness_nm:35}]}
  const spec={source:'synthetic',incident_W_m2:1000,z_intervals:4,probes:[{x_nm:175,y_nm:-120}],
    partition:{x_nm:[-437.5,0,437.5],y_nm:[-py/2,0,py/2]}}
  const r=crossed({...geom,nearfield:{...spec,compare_harmonics:2}}).nearfield
  const fine=crossed({...geom,nearfield:{...spec,z_intervals:8,subpixels:8}}).nearfield
  check(r.operator_error_l1<5e-8 && r.volume_error_l1>3e-5,'separate axial and spatial errors')
  check(fine.operator_error_l1<r.operator_error_l1/10 &&
    fine.volume_error_l1<r.volume_error_l1/3,'stack quadrature refinement')
  near(r.layers[1].partition.operator_error,0)
  check(r.refinement.pixel_l1_change>.00018 && r.interfaces[0].points[0].tangential_E_gap_V_m>90 &&
    r.refinement.interfaces[0].points[0].tangential_E_gap_V_m>50,'unresolved interface truncation')
  near(r.interfaces[0].points[0].tangential_H_gap_A_m,0)
}

// Independent physical-space clipping of translated image cells. Both
// optical layers absorb and the coarse z grid cuts their interface.
{
  const px=875,py=560/.62
  const device={wavelength_nm:560,period_nm:px,period_y_nm:py,
    layers:[{indices:[[[1.5,.01],1],[1,1]],shift_x_nm:-130,shift_y_nm:-210,thickness_nm:60},
      {indices:[[1,[1.7,.02]],[1,1.1]],shift_x_nm:50,shift_y_nm:-90,thickness_nm:35}]}
  function map(shape,corner_nm,atol=.001) {
    return crossed({...device,nearfield:{source:'synthetic',incident_W_m2:1000,z_intervals:4,
      partition:{x_nm:[-px/2,0,px/2],y_nm:[-py/2,0,py/2]},
      volume:{origin_m:[1e-6,2e-6,3e-6],stack_shape:shape,corner_nm,atol}}}).nearfield
  }
  const f=map([2,2,3]), v=f.heat, g=v.grid
  const dv=g.spacing_m.reduce((a,b)=>a*b)
  const watts=g.generation_W_m3.map(x=>x*dv)
  for (let i=0;i<4;i++) {
    const sampled=f.layers.reduce((s,l)=>s+l.partition.sampled_A.flat()[i],0)
    near((watts[i]+watts[i+4]+watts[i+8])/f.incident_cell_W,sampled,1e-12)
  }
  const box=(grid,k,j)=>{
    const i=Math.floor(k/[1,grid.shape[0],grid.shape[0]*grid.shape[1]][j])%grid.shape[j]
    return grid.origin_m[j]+i*grid.spacing_m[j]
  }
  const planes=v.layers.map(()=>[0,0,0])
  watts.forEach((power,k)=>{
    let expected=0
    f.layers.forEach(({heat:{grid:s}},j)=>s.generation_W_m3.forEach((density,h)=>{
      if (!density) return
      const length=(i,delta)=>{
        const a=box(s,h,i)+delta,b=box(g,k,i)
        return Math.max(0,Math.min(a+s.spacing_m[i],b+g.spacing_m[i])-Math.max(a,b))
      }
      for (const x of [-px,0,px]) for (const y of [-py,0,py]) {
        const w=density*length(0,x*1e-9)*length(1,y*1e-9)*length(2,0)
        expected+=w
        planes[j][Math.floor(k/4)]+=w
      }
    }))
    near(power/v.total_W,expected/v.total_W,1e-12)
  })
  v.layers.forEach((l,j)=>{
    near(l.mapped_W/l.total_W,1)
    near(l.z_power_W.map(p=>p/v.total_W),planes[j].map(p=>p/v.total_W),1e-12)
  })
  near(v.spill_W,(planes[0][1]*2+planes[1][1]*17)/19,1e-24)
  check(v.spill_W/v.total_W>.07 && Math.abs(v.balance_error_W)<1e-25,'power conserved despite smearing')
  const aligned=map([3,5,19],[17,-101]).heat
  near(aligned.spill_W,0,1e-24)
  const shifted=map([3,5,19],[17+px,-101-py]).heat
  near(shifted.grid.generation_W_m3.map((x,i)=>(x-aligned.grid.generation_W_m3[i])/1e9),
    Array(3*5*19).fill(0),1e-12)
  const failed=map([2,2,3],undefined,0).heat
  check(failed.status==='loss_unresolved' && failed.grid===null,'preserve optical heat gate')
}

// Uniform disk of incident power waves at one air/glass interface.
// Integrate Fresnel transmission in squared transverse radius. For an
// x drive, the azimuth average of sin²(phi) cos²(phi) equals 1/8.
{
  const beam={source:'synthetic',power_W:1,na:.4,pupil_na:.2}
  const plate={wavelength_nm:600,period_nm:200,thickness_nm:50,indices:[[1.5]],substrate_n:1.5}
  const r=crossed({...plate,beam}).beam
  let T=0,cross=0,pupil=0
  for (let i=0;i<2048;i++) {
    const u=(i+.5)/2048,a=Math.sqrt(1-.16*u),b=Math.sqrt(2.25-.16*u)
    const tp=2*Math.sqrt(a*b)/(1.5*a+b/1.5),ts=2*Math.sqrt(a*b)/(a+b)
    T+=(tp*tp+ts*ts)/4096
    cross+=(tp-ts)**2/16384
    if (u<.25) pupil+=(tp*tp+ts*ts)/4096
  }
  near(r.T,T,5e-8)
  near(r.cross_T00,cross,1e-9)
  near(r.collected_T00,pupil,1e-9)
  near(r.balance_W,0)
  near(r.frozen.T,.96)
  const vacuum=crossed({...plate,indices:[[1]],substrate_n:1,
    beam:{...beam,jones:[[.6,0],[0,.8]]}}).beam
  near(vacuum.collected_T00,.25)
  near(vacuum.cross_T00,0)
  for (const extra of [{angle_deg:1},{period_nm:375},{period_nm:900},{beam:{...beam,pupil_na:.6}}]) {
    let rejected=false
    try { crossed({...plate,beam,...extra}) } catch(e) { rejected=e instanceof RangeError }
    check(rejected,'unsupported beam geometry')
  }
}

// A genuine 2D cell. Axial azimuth samples alone miss polarization
// conversion, while the normal plane-wave estimate misses heating.
{
  const r=crossed({wavelength_nm:560,period_nm:420,period_y_nm:395,
    indices:[[1.5,1],[1,[1.7,.03]]],thickness_nm:110,
    beam:{source:'synthetic',power_W:.05,na:.22,pupil_na:.12}}).beam
  near(r.layer_W[0],r.powers_W.A)
  near(r.balance_W,0)
  check(r.angular_correction.A>.00032 && r.radial.max<1e-5 &&
    r.azimuthal.max<1e-5,'beam correction exceeds sampled integration changes')
  check(r.cross_T00>9e-7 && r.frozen.cross_T00<1e-16,'two-dimensional polarization conversion')
  near(r.azimuthal.cross_T00,r.cross_T00,1e-12)
}

// Two front orders with equal incident watts but different cosines.
// Both s axes coincide. Reversing the second input phase reverses
// interference. Translating the structure gives the same phase change.
{
  const a=.64,b=.62,q=Math.sqrt(1-a*a-b*b),P=1e-10
  const panel={wavelength_nm:560,period_nm:560/a,period_y_nm:560/b,thickness_nm:80,
    indices:[[[1.5,.02],1],[1,1]],azimuth_deg:Math.atan2(b,a)*180/Math.PI}
  const port=(m,x,y)=>({m,n:m,jones:[[0,0],[1,0]],amplitude_sqrt_W:[x*1e-5,y*1e-5]})
  const drive=phase=>({source:'synthetic',inputs:[port(0,1,0),port(1,Math.cos(phase),Math.sin(phase))]})
  const run=(phase,extra={})=>crossed({...panel,...extra,coherent:drive(phase)}).coherent
  const plus=run(0),minus=run(Math.PI),quarter=run(Math.PI/2)
  const translated=run(0,{shift_x_nm:panel.period_nm/8,shift_y_nm:panel.period_y_nm/8})
  for (const r of [plus,minus,quarter,translated]) {
    near(r.incident_W/P,2)
    near(r.balance_W/P,0)
    near(r.layer_W[0]/P,r.absorbed_W/P)
  }
  for (const o of plus.orders) {
    const match=r=>find(r,o.m,o.n,o.side)
    near((o.power_W+match(minus).power_W)/(2*P),o.incoherent_W/P)
    near(match(quarter).power_W/P,match(translated).power_W/P)
    const swing=Math.hypot(o.interference_W,match(quarter).interference_W)
    near(o.phase_range_W.map(v=>v/P),[(o.incoherent_W-swing)/P,(o.incoherent_W+swing)/P])
  }
  check(find(quarter,0,0,'T').power_W/P>1.05 && find(minus,0,0,'T').power_W/P<.92,
    'phase-dependent common output')
  // Independent volume loss in the weak absorption limit. Integrate the
  // incident interference over x,y in the negative quadrant and all z.
  const eps=1e-6,D=2*Math.PI*80/560,v=(q-1)*D/2
  for (const phase of [0,Math.PI/2,Math.PI]) {
    const result=run(phase,{indices:[[[1,eps/2],1],[1,1]]})
    const expected=eps*D*(.25*(1+1/q)-2*Math.sin(v)/v*Math.cos(phase+v)/(Math.PI**2*Math.sqrt(q)))
    near(result.absorbed_W/(P*expected),1,3e-6)
  }
  const vacuum=run(0,{indices:[[1]]})
  near(vacuum.transmitted_W/P,2)
  for (const m of [0,1]) near(find(vacuum,m,m,'T').power_W/P,1)
  for (const invalid of [port(0,1,0),port(2,1,0),port(1,0,0)]) {
    let rejected=false
    try { crossed({...panel,coherent:{source:'synthetic',inputs:[port(0,1,0),invalid]}}) }
    catch(e) { rejected=e instanceof RangeError }
    check(rejected,'distinct propagating drives with positive power')
  }
}

// Independent static upper and dual lower energies. A checkerboard
// is self-dual. Its tensor is exactly 3 I, unlike a lamellar stack.
{
  const static_cell={subdivisions:8}
  const run=indices=>crossed({...checker,indices,static_cell}).static_cell
  const square=run(checker.indices)
  for (const r of [square.uniform,square.graded]) {
    near(r.estimate,[[3,0],[0,3]])
    check(r.lower[0][0]<3 && r.upper[0][0]>3,'dual sandwich')
    near(r.slab_R,[ref.R,ref.R])
  }
  check(square.graded.width<square.uniform.width/2,'checkerboard corner resolution')
  const stripes=run([[1,3]])
  for (const r of [stripes.uniform,stripes.graded]) {
    near(r.upper,[[1.8,0],[0,5]])
    near(r.lower,r.upper)
  }
  const indices=[[1,3,1],[1,3,3],[1,1,1]]
  const angle=run(indices), g=angle.graded
  const mirrored=run(indices.map(row=>row.slice().reverse())).graded
  near(mirrored.estimate[0][1],-g.estimate[0][1])
  near(mirrored.cross_R,g.cross_R)
  check(g.width<.007 && g.width<angle.uniform.width &&
    g.midpoint[0][1]>g.radius[0][1] && g.radius[0][1]/g.midpoint[0][1]>.03,
    'positive but relatively uncertain mixed component')
  check(Math.abs(g.crossed_minus_slab_R[0]/g.slab_R[0])<.04 &&
    Math.abs(g.crossed_cross_R/g.cross_R-1)>.5,'power hides crossed discrepancy')
  for (const change of [{indices:[[[1,.1]]]},{static_cell:{subdivisions:40}},{angle_deg:1}]) {
    let rejected=false
    try { crossed({...checker,static_cell,...change}) } catch(e) { rejected=e instanceof RangeError }
    check(rejected,'static domain')
  }
}

// Enforce inversion symmetry on transverse Fourier operators, without
// fitting to the static reference. Probe the high-contrast dynamic limit.
{
  const dual=input=>crossed({...input,factorization:'dual_mean'})
  const coarse=dual({...checker,period_nm:16}), small=dual(checker)
  for (let i=0;i<2;i++) {
    const delta=Math.abs(small.R[i]-ref.R)
    check(delta<.00005 && delta<Math.abs(coarse.R[i]-ref.R)/2 &&
      delta<Math.abs(first.R[i]-ref.R)/500,'self-dual limit')
  }
  const graded=dual({...checker,harmonics:2})
  near(graded.R,[ref.R,ref.R],6e-5)
  near(graded.A,[0,0],1e-7)
  // One-dimensional post array agrees with the separate conical solver.
  const linear=dual({...stripe,indices:[[1,3,3,1]],period_y_nm:250,shift_x_nm:70})
  const line=conical({...stripe,fill:.5,ridge_n:3,groove_n:1,shift_nm:70})
  for (const o of line.orders) near(find(linear,o.m,0,o.side).jones,o.jones)
  // Finite-period asymmetric mixed-order problem. Rotate the material
  // and the illumination together, then inspect the full power form.
  const asymmetric=dual({...both,indices:[[1,3,1],[1,1.7,3]]})
  const turned=dual({...both,period_nm:700,period_y_nm:740,azimuth_deg:121,
    shift_x_nm:50,shift_y_nm:73,indices:[[1,1],[1.7,3],[3,1]]})
  for (const o of asymmetric.orders) near(o.jones,find(turned,-o.n,o.m,o.side).jones)
  near(asymmetric.loss.flat(2),Array(8).fill(0))
  const front=dual(pattern), reverse=dual({...pattern,angle_deg:-19})
  for (const side of ['R','T']) {
    const a=find(front,0,0,side).jones, b=find(reverse,0,0,side).jones
    for (let i=0;i<2;i++) for (let j=0;j<2;j++)
      near(a[i][j],b[j][i].map(v=>side==='R' && i!==j?-v:v))
  }
  // Counterexample to assuming a universal benefit at fixed H.
  const post={...checker,indices:[[1,3],[1,1]],static_cell:{subdivisions:8}}
  const gap=r=>Math.abs(r.static_cell.graded.crossed_minus_slab_R[0])
  check(gap(dual(post))>gap(crossed(post)),'retain single-post caveat')
  for (const input of [patterned,{...checker,nearfield}]) {
    let rejected=false
    try { dual(input) } catch(e) { rejected=e instanceof RangeError }
    check(rejected,'unsupported dual mode')
  }
}

// Eliminate high longitudinal fields without propagating their full
// Maxwell state. Compare to both the static and full dynamic references.
{
  const post={...checker,indices:[[1,3],[1,1]],static_cell:{subdivisions:8}}
  const basal=crossed(post), enriched=crossed({...post,longitudinal_harmonics:4})
  const gap=r=>Math.abs(r.static_cell.graded.crossed_minus_slab_R[0])
  check(gap(enriched)<gap(basal)/8 && enriched.longitudinal.added_modes===72 &&
    enriched.longitudinal.residual<1e-10,'isolated post')
  const cell={...checker,indices:[[1,3,1],[1,3,3],[1,1,1]],period_nm:75}
  const low=crossed(cell), reduced=crossed({...cell,longitudinal_harmonics:2})
  const full=crossed({...cell,harmonics:2})
  const cross=r=>Math.hypot(...find(r,0,0,'R').jones[1][0])**2
  check(Math.abs(reduced.R[0]-full.R[0])<Math.abs(low.R[0]-full.R[0])/4 &&
    Math.abs(cross(reduced)-cross(full))<Math.abs(cross(low)-cross(full))/50,
    'compare omitted fields at identical material bandwidth')
  near(reduced.longitudinal.min_k_over_material_k,16/3)
  near(reduced.loss.flat(2),Array(8).fill(0))
  // Exchanging unequal periods rotates the eliminated gradient directions.
  const probe={...cell,period_y_nm:100,angle_deg:19,azimuth_deg:31,
    shift_x_nm:16,shift_y_nm:-5,longitudinal_harmonics:3}
  const a=crossed(probe)
  const b=crossed({...probe,period_nm:100,period_y_nm:75,azimuth_deg:121,
    shift_x_nm:5,shift_y_nm:16,indices:[[1,1,1],[1,3,3],[1,3,1]]})
  for (const o of a.orders) near(o.jones,find(b,-o.n,o.m,o.side).jones)
  const invariant={...cell,indices:[[1,3]]}
  const stripe=crossed(invariant)
  const enhanced=crossed({...invariant,longitudinal_harmonics:4})
  for (const o of stripe.orders) near(o.jones,find(enhanced,o.m,o.n,o.side).jones)
  for (const change of [{period_nm:410},{longitudinal_harmonics:1},{indices:[[[1,.1]]]}]) {
    let fail=false
    try { crossed({...cell,longitudinal_harmonics:2,...change}) } catch(e) { fail=e instanceof RangeError }
    check(fail,'invalid longitudinal tail')
  }
}

// Revisit the two-line detector from crossedlines. The transverse
// stencil changes, but the pixel boundaries and material stay fixed.
function stencilStudy() {
  // Uniform tilted slab at the effective discrete incidence. Compare
  // against an independently propagated lossy film for both input axes.
  const plate={wavelength_nm:600,period_nm:330,period_y_nm:305,angle_deg:27,azimuth_deg:13,
    indices:[[[1.8,.02]]],thickness_nm:38,staggered_grid:[3,3],staggered_order:4}
  const slab=crossed(plate).staggered
  const angle_deg=180*Math.acos(slab.incident.direction[2])/Math.PI
  for (const [j,polarization] of ['p','s'].entries()) {
    const analytic=film({angle_deg,wavelength_nm:600,substrate_n:1,polarization,
      layers:[{thickness_nm:38,n:[1.8,.02]}]})
    near(slab.R[j],analytic.R)
    near(slab.A[j],analytic.A)
  }
  const base={period_nm:720,period_y_nm:480,thickness_nm:90,indices:[[2.3,1],[1,1]]}
  const receiver={axis:[0,0,1],na:.70}
  let failed=false
  try { crossed({...base,wavelength_nm:515,staggered_grid:[4,6]}) }
  catch(e) { failed=e instanceof RangeError && /propagation sets differ/.test(e.message) }
  check(failed,'second-order false propagating mode')
  function run(nx,ny,order) {
    const readings=[],rates=[0,0]
    for (const [w,input] of [[515,1e-6],[585,2.85e-6]]) {
      const r=crossed({...base,wavelength_nm:w,receiver,staggered_grid:[nx,ny],staggered_order:order})
      const grid=r.staggered
      check(grid.curl_order===order,'reported stencil')
      near(grid.A,[0,0],1e-7)
      // Differentiate the incident Fourier exponential directly
      // at signed half-cell sites. No modified-wavenumber shortcut.
      const h=base.period_nm/nx
      const at=u=>Math.sin(2*Math.PI*u/nx)
      const derivative=order===2?at(.5)-at(-.5):
        9/8*(at(.5)-at(-.5))-(at(1.5)-at(-1.5))/24
      near(find(grid,1,0,'T').direction[0],w*derivative/(2*Math.PI*h))
      if (nx===6 && w===515) {
        check(w/base.period_nm>receiver.na,'first orders geometrically excluded')
        const switched=r.receiver.staggered.switches
        check(switched.length===(order===2?2:0),'aperture shift from curl dispersion')
      }
      // A separate NA=0.30 measurement admits only the zero order.
      check(grid.orders.every(o=>o.side!=='T' || (!o.m&&!o.n) ||
        Math.hypot(...o.direction.slice(0,2))>.30),'unexpected small-aperture order')
      const [p,s]=find(grid,0,0,'T').power
      const detected_W=input*(p+s)/2
      const photons=detected_W*w*1e-9/(6.62607015e-34*299792458)
      rates.forEach((_,i)=>{ rates[i]+=photons*(.15+.02*i+.0065*(w-500)) })
      readings.push({wavelength_nm:w,detected_W,direction_error:grid.max_direction_change,
        switches:r.receiver.staggered.switches.length})
    }
    const result={nx,ny,order,readings,rates}
    console.log(result)
    return result
  }
  const old=run(6,6,2),square=run(6,6,4)
  const horizontal=run(6,4,4),vertical=run(4,6,4),held=run(4,8,4)
  for (const i of [0,1]) {
    const error=square.readings[i].direction_error
    check(error<old.readings[i].direction_error/7,'fourth-order direction improvement')
    near(error,horizontal.readings[i].direction_error)
  }
  check(horizontal.rates[0]>4.4e12 && [square,vertical,held].every(r=>r.rates[1]<4.4e12),
    'receiver decision still sensitive to y support')
}

// Separate y dispersion from the y material sampling at fixed 4x4
// Fourier support, then refine the remaining curl and support on the same material grid.
function evanescentStudy() {
  const device={period_nm:720,period_y_nm:480,thickness_nm:90,indices:[[2.3,1],[1,1]],
    staggered_order:4}
  function measure(w,ny,count,exact,swap=false) {
    const spec=swap?{...device,period_nm:480,period_y_nm:720,azimuth_deg:90}:device
    const r=crossed({...spec,wavelength_nm:w,staggered_grid:swap?[ny,4]:[4,ny],
      staggered_probe:{axis:swap?'x':'y',material_count:count,exact_first:exact}}).staggered
    near(r.A,[0,0],1e-7)
    const decay=2*Math.PI*Math.sqrt(1/480**2-1/w**2)
    near(r.probe.exact_decay_per_nm,[decay,decay],1e-13)
    check(r.probe.discrete_decay_per_nm[0]<decay,'curl underestimates axial decay')
    const power=find(r,0,0,'T').power
    return (power[0]+power[1])/2
  }
  const results=[]
  for (const w of [515,585]) {
    const base=measure(w,4,4,false)
    const first=measure(w,4,4,true)
    const sites=measure(w,4,6,false)
    const both=measure(w,4,6,true)
    const wider=measure(w,6,6,true)
    const held=measure(w,8,8,true)
    near(measure(w,4,6,true,true),both,1e-8)
    check(Math.abs(first-held)<Math.abs(base-held)/4,'first-pair correction reduces discrepancy')
    const interaction=both-first-sites+base
    check(Math.abs(interaction)>.03,'dispersion and material sampling interact')
    const report={w,base,first,sites,both,wider,held,
      dispersion_change:first-base,site_change:sites-base,interaction,remaining_grid_change:wider-both}
    near(report.dispersion_change+report.site_change+interaction+report.remaining_grid_change,wider-base)
    results.push(report)
  }
  const rates={}
  for (const key of ['base','first','sites','both','wider','held']) {
    rates[key]=[0,.02].map(offset=>results.reduce((sum,r,j)=>
      sum+r[key]*(j?2.85:1)*1e-15*r.w/(6.62607015e-34*299792458)*
        (.15+.0065*(r.w-500)+offset),0))
  }
  check(rates.base[0]>4.4e12 && rates.sites[0]<4.4e12 && rates.sites[1]>4.4e12 &&
    ['first','both','wider','held'].every(k=>rates[k][1]<4.4e12),'receiver sensitivity')
  console.log(JSON.stringify({results,rates}))
  for (const invalid of [{axis:'x',exact_first:true},{axis:'y',material_count:5,exact_first:true}]) {
    let failed=false
    try { crossed({...device,wavelength_nm:515,staggered_grid:[4,4],staggered_probe:invalid}) }
    catch(e) { failed=e instanceof RangeError }
    check(failed,'reject open-order intervention or unaligned material sites')
  }
}

function mirrorStudy() {
  const device={period_nm:720,period_y_nm:480,thickness_nm:90,indices:[[2.3,1],[1,1]]}
  const q={...device,wavelength_nm:515,mirror_harmonics:1}
  for (const change of [{angle_deg:1},{indices:[[1,2,3]]},{substrate_n:1.1},{indices:[[[1,.1]]]}]) {
    let rejected=false
    try { crossed({...q,...change}) } catch (e) { rejected=e instanceof RangeError }
    check(rejected,'invalid mirror control')
  }
  const flat=crossed({...q,indices:[[1.5]]}).mirror
  const reference=film({wavelength_nm:515,substrate_n:1,polarization:'s',
    layers:[{n:1.5,thickness_nm:90}]})
  near(flat.T0_unpolarized,reference.T)
  const results=[]
  for (let h=1;h<=5;h++) {
    const lines=[515,585].map((w,i)=>{
      const full=crossed({...device,wavelength_nm:w,harmonics:h<=2?h:1,mirror_harmonics:h})
      const {channels,T0_unpolarized:T0}=full.mirror
      channels.forEach((c,j)=>{
        near(c.R+c.T,1)
        if (h<=2) {
          near([c.R,c.T],[full.R[j],full.T[j]])
          for (const side of ['R','T']) {
            const J=find(full,0,0,side).jones
            near(side==='R'?c.r:c.t,J[j][j])
            near(J[j][1-j],[0,0])
          }
        }
      })
      const photons=(i?2.85:1)*1e-15*w/(6.62607015e-34*299792458)
      return {w,T0,rate:[.15,.17].map(x=>photons*T0*(x+.0065*(w-500)))}
    })
    const rate=lines[0].rate.map((x,j)=>x+lines[1].rate[j])
    check(h===1?rate[0]>4.4e12:rate[1]<4.4e12,'synthetic decision')
    results.push({h,lines,rate})
  }
  const [,a,b,c,d]=results
  check(b.lines[0].T0-a.lines[0].T0>.05 && b.lines[1].T0<a.lines[1].T0 &&
    Math.abs(b.rate[0]/a.rate[0]-1)<.002,'spectral cancellation')
  near(d.lines.map(l=>l.T0),[.77196145,.63061088],1e-7)
  check(Math.abs(c.rate[1]-d.rate[1])<6e9,'last rate difference')
  console.log(JSON.stringify(results))
}

function edgeStudy() {
  const device={period_nm:720,period_y_nm:480,thickness_nm:90,indices:[[2.3,1],[1,1]]}
  function solve(w,size,consistent,indices=device.indices) {
    return crossed({...device,wavelength_nm:w,indices,mirror_elements:{size,consistent}}).mirror
  }
  // Lumped mass recovers the staggered stencil including Nyquist edges.
  const fd=crossed({...device,wavelength_nm:585,staggered_grid:[4,4]}).staggered
  solve(585,4,0).channels.forEach((c,j)=>{
    near([c.R,c.T],[fd.R[j],fd.T[j]])
    near(c.t,find(fd,0,0,'T').jones[j][j])
  })
  for (const args of [[515,4,0],[585,6,1.1],[585,4,1,[[1,2,1]]]]) {
    let rejected=false
    try { solve(...args) } catch (e) { rejected=e instanceof RangeError }
    check(rejected,'open-channel, mass or alignment guard')
  }
  // Scalar TE Born projection of a 50% stripe onto both ±1 transmitted
  // harmonics. Source/hat overlap and port dispersion enter separately.
  for (const beta of [0,.5,1]) {
    const delta=1e-4,N=6,w=585
    const s=solve(w,N,beta,[[Math.sqrt(1+delta),1]]).channels[1]
    const a=Math.PI/N,M=1-2*beta*Math.sin(a)**2/3
    const q=Math.sqrt(1-(w/device.period_nm*Math.sin(a)/a)**2/M)
    const L=2*Math.PI*device.thickness_nm/w,u=L*(1-q)/2
    const C=Math.cos(a)/(N*Math.sin(a)*Math.sqrt(M))
    const born=(L*delta*C*Math.sin(u)/u)**2/(2*q)
    near((s.T-s.T0)/born,1,1e-4)
  }
  function measure(size,consistent) {
    const lines=[515,585].map((w,i)=>{
      const r=solve(w,size,consistent)
      const photons=(i?2.85:1)*1e-15*w/(6.62607015e-34*299792458)
      return {w,T0:r.T0_unpolarized,ps:r.channels.map(c=>c.T0),
        rate:[.15,.17].map(x=>photons*r.T0_unpolarized*(x+.0065*(w-500)))}
    })
    const rate=lines[0].rate.map((v,j)=>v+lines[1].rate[j])
    check(rate[1]<4.4e12,'synthetic upper QE response')
    console.log(JSON.stringify({size,consistent,lines,rate}))
    return lines
  }
  const a=measure(8,1),b=measure(8,.5),c=measure(12,1),d=measure(12,.5)
  for (let i=0;i<2;i++)
    check(Math.abs(c[i].T0-d[i].T0)<.5*Math.abs(a[i].T0-b[i].T0),'spread reduction')
  near(c[0].ps,[.55300285,.81794607],1e-7)
  near(d[0].ps,[.76298489,.83488672],1e-7)
  check(d[0].ps[0]-c[0].ps[0]>.2 && d[0].ps[1]-c[0].ps[1]<.02,'p-dominated spread')
}

function edgeCurlStudy() {
  const device={period_nm:720,period_y_nm:480,wavelength_nm:515,thickness_nm:90}
  const stripe={...device,indices:[[2.3],[1]]}
  function run(q,spectral_curl,size=6,consistent=1) {
    const r=crossed({...q,mirror_elements:{size,consistent,spectral_curl}}).mirror
    for (const c of r.channels) near(c.R+c.T,1)
    return r
  }
  const power=r=>r.channels.map(c=>c.T0)
  let rejected=false
  try { run(stripe,'z') } catch (e) { rejected=e instanceof RangeError }
  check(rejected,'invalid curl axis')
  // Invariance in x decouples all nonzero x modes. After rotating the
  // stripe, p here maps to s of the independent 1D calculation.
  const original=power(run(stripe)),y=power(run(stripe,'y'))
  near(power(run(stripe,'x')),original)
  near(power(run(stripe,'xy')),y)
  const rotated={...device,period_nm:480,period_y_nm:720,indices:[[2.3,1]]}
  near(power(run(rotated,'x')).reverse(),y)
  function reference(harmonics) {
    return conical({period_nm:480,wavelength_nm:515,thickness_nm:90,
      ridge_n:2.3,groove_n:1,fill:.5,harmonics}).T.slice().reverse()
  }
  const low=reference(4),ref=reference(6)
  near(low,ref,.004)
  near(y,ref,.02)
  check(original.every((v,i)=>Math.abs(v-ref[i])>.30),'stripe dispersion')
  // Open ±1 in x. A normal electric field is constant on each x edge.
  // Its first-order source overlap excludes the tangential hat factor.
  const delta=1e-4,L=2*Math.PI*90/515,q=Math.sqrt(1-(515/720)**2)
  const C=1/(6*Math.sin(Math.PI/6)),u=L*(1-q)/2
  const born=q*(L*delta*C*Math.sin(u)/u)**2/2
  const p=run({...device,indices:[[Math.sqrt(1+delta),1]]},'x').channels[0]
  near((p.T-p.T0)/born,1,1e-4)
  const rows=[1,.5].map(consistent=>{
    const pattern={...device,indices:[[2.3,1],[1,1]]}
    const before=power(run(pattern,undefined,8,consistent))
    const lines=[515,585].map(w=>run({...pattern,wavelength_nm:w},'y',8,consistent))
    const rate=[.15,.17].map(x=>lines.reduce((s,r,j)=>{
      const w=515+70*j
      return s+r.T0_unpolarized*(j?2.85:1)*1e-15*w*(x+.0065*(w-500))/(6.62607015e-34*299792458)
    },0))
    return {consistent,before,after:power(lines[0]),rate}
  })
  check(rows[1].before[0]-rows[0].before[0]>.45 &&
    Math.abs(rows[1].after[0]-rows[0].after[0])<.11,'p spread')
  near(rows.map(r=>r.rate[1]/1e12),[4.175609,4.203955],1e-5)
  console.log(JSON.stringify({original,y,low,ref,rows}))
}
