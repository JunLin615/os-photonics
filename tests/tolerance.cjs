'use strict'

const tolerance = require('../os_photonics/tolerance.cjs')
const air = {wavelength_nm:532,polarization:'s',substrate_n:1}
const layer = d => ({n:2,thickness_nm:d})
const evaluate = d => tolerance({...air,layers:[layer(d)]})

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}
function expect(ok) {
  if (!ok) throw new Error('Unexpected process assessment')
}

// Air / dielectric / air Airy reflectance u/(1+u), u = C sin²(qd).
const q = 4*Math.PI/532, C = 9/16
const d = 42
const u = C*Math.sin(q*d)**2
const slope = C*q*Math.sin(2*q*d)/(1+u)**2
const central = evaluate(d).sensitivities[0]
near(central.slope_per_nm.R,slope,1e-8)
near(central.slope_per_nm.T,-slope,1e-8)
near(central.slope_per_nm.A,0,1e-12)
const extremum = evaluate(66.5).sensitivities[0]
near(extremum.slope_per_nm.R,0,1e-12)
near(extremum.curvature_per_nm2.R,-2*C*q*q/(1+C)**2,1e-9)
const boundary = evaluate(0).sensitivities[0]
expect(boundary.stencil==='forward')
near(boundary.slope_per_nm.R,0,1e-9)
near(boundary.curvature_per_nm2.R,2*C*q*q,1e-8)

const input = {
  ...air, layers:[{...layer(60),material_id:'H',bounds_nm:[58,62]},
    {...layer(40),material_id:'H'}],
  allowed_materials:['H'], limits:{A:[0,1]},
  scenarios:[{id:'batch',relative:0.01,delta_nm:[1,-1],points:[
    {x_mm:-5,y_mm:0,weight:3,relative:-0.01},
    {x_mm:5,y_mm:0,weight:1,relative:0.01,delta_nm:[0,1]}]}]
}
const saved = JSON.stringify(input)
const result = tolerance(input)
expect(JSON.stringify(input)===saved)
expect(result.nominal.pass)
const scenario = result.scenarios[0]
const [left,right] = scenario.samples
near(left.thickness_nm[0],61,1e-14)
near(left.thickness_nm[1],39,1e-14)
near(right.thickness_nm[0],62.2,1e-14)
near(right.thickness_nm[1],40.8,1e-14)
near(scenario.pass_fraction,0.75,1e-14)
expect(!scenario.pass && right.violations[0].reason==='thickness_nm')
// Adjacent identical materials equal one layer of their summed thickness.
near(scenario.mean.R,(3*evaluate(100).nominal.R+evaluate(103).nominal.R)/4,1e-13)
expect(!tolerance({...input,allowed_materials:['L']}).nominal.pass)
expect(!tolerance({...input,limits:{R:[0.9,1]}}).nominal.pass)

for (const invalid of [{scenarios:[{id:'bad',delta_nm:[1]}]},
  {scenarios:[{id:'bad',relative:-2}]}, {step_nm:0}, {limits:{T:[1,0]}},
  {scenarios:[{id:'bad',points:[{x_mm:0,y_mm:0,weight:0}]}]}]) {
  let rejected = false
  try { tolerance({...input,...invalid}) } catch (e) { rejected = e instanceof RangeError }
  expect(rejected)
}
