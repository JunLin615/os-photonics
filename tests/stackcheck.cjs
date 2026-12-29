'use strict'

const checkStack = require('../os_photonics/stackcheck.cjs')
const base = {wavelength_nm:532,period_nm:800}
const run = layers => checkStack({...base,layers})

function near(actual,expected,tol) {
  if (!(Math.abs(actual-expected)<=tol)) {
    throw new Error('Got '+actual+', expected '+expected+' +/- '+tol)
  }
}

// Empty optical contrast. A quarter vacuum wavelength must transmit +i
// with the phase observed at the exit, while reflection phase is undefined.
const transparent = run([{thickness_nm:133,fill:0.4,shift_nm:-237,ridge_n:1,groove_n:1}])
const quarter = run([{thickness_nm:532/6,n:1.5}])
const half = run([{thickness_nm:266,n:1}])
for (const pol of ['TE','TM']) {
  const {reference,grids} = transparent[pol]
  near(reference.r[0],0,0)
  near(reference.t[1],1,1e-14)
  near(grids.at(-1).t[1],1,1e-8)
  if (grids[0].errors.r.phase_rad!==null) throw new Error('Undefined phase was assigned')
  near(grids[0].errors.r.absolute/grids[1].errors.r.absolute,4,0.02)
  // Crossing +pi to -pi gives a small positive phase change.
  const phase = half[pol].grids.at(-1).errors.t.phase_rad
  if (!(phase>0 && phase<1e-4)) throw new Error('Phase sign or wrap error')
  near(quarter[pol].reference.r[0],-5/13,1e-14)
  near(quarter[pol].reference.t[1],12/13,1e-14)
  near(quarter[pol].grids.at(-1).r[0],-5/13,2e-5)
}

// Asymmetric oblique absorbing stack. A zero-fill ridge and a full-fill
// groove may have unused indices that differ from the physical material.
const asymmetric = {...base,angle_deg:29,substrate_n:1.4,
  layers:[{thickness_nm:43.1,fill:0,ridge_n:2,groove_n:[1.7,0.03]},
    {thickness_nm:112.4,fill:1,ridge_n:[1.3,0.04],groove_n:1}]}
const result = checkStack(asymmetric)
near(result.reference_planes_nm[1],155.5,1e-13)
near(result.TE.reference.A,0.12650700458149,1e-12)
near(result.TM.reference.A,0.13186958164654,1e-12)
for (const {reference,grids} of [result.TE,result.TM]) {
  const fine = grids.at(-1)
  near(fine.errors.max_layer_absolute,0,6e-6)
  near(fine.errors.r.absolute,0,4e-5)
  near(fine.errors.t.absolute,0,4e-5)
  for (const g of grids) {
    near(g.balance_error,0,1e-10)
    near(g.nonzero_order_max,0,1e-13)
    near(g.errors.layer_absorption.reduce((a,b) => a+b),g.errors.A,1e-13)
    for (let i=0; i<2; i++) {
      near(g.errors.layer_absorption[i],g.layer_absorption[i]-reference.layer_absorption[i],1e-14)
    }
  }
  if (!(fine.errors.max_layer_absolute<grids[0].errors.max_layer_absolute/10)) {
    throw new Error('Layer loss failed to refine')
  }
}

const tir = checkStack({...base,incident_n:1.5,angle_deg:50,
  layers:[{thickness_nm:100,n:1.2}],harmonics:0,slices:[128]})
for (const pol of ['TE','TM']) {
  const g = tir[pol].grids[0]
  near(g.R,1,1e-12)
  near(g.T,0,0)
  near(g.errors.t.absolute,0,5e-6)
  if (g.nonzero_order_max!==null) throw new Error('Missing orders reported as tested')
}

for (const changes of [{slices:[32,32]}, {phase_floor:-1},
  {layers:[{thickness_nm:10,fill:0.5,ridge_n:2,groove_n:1}]}]) {
  let rejected = false
  try { checkStack({...asymmetric,...changes}) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Expected invalid input rejection')
}
