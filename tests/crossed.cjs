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
