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
