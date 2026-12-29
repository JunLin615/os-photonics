'use strict'

const solve = require('../os_photonics/jonestable.cjs')
const oblique = require('../os_photonics/oblique.cjs')
const setup = {source:'synthetic',device:{task:'oblique',incident_n:1,substrate_n:1.3,
  layers:[{axis:[1,1,0],n_o:[1.4,0.02],n_e:1.7,thickness_nm:150}]},
  wavelengths_nm:[530,534],angles_deg:[19,21]}
const table = JSON.parse(JSON.stringify(solve(setup)))
function near(a,b,tol=1e-11) {
  if (!(Math.abs(a-b)<=tol)) throw new Error('Got '+a+', expected '+b)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected Jones table status')
}
const ray = {wavelength_nm:531,angle_deg:19.5}
const output = solve({table,...ray})
check(output.status==='interpolated' && output.evidence.angle>output.evidence.wavelength)
near(output.t[0][1][0],-0.1295049145816)
check(output.interpolation_gap[0][0][0]>0.0001)

// Independent reader for this held-out query, with known u=v=1/4.
for (const channel of ['r','t','loss']) {
  const values = table.nodes.flat().map(o => o[channel].flat(2))
  output[channel].flat(2).forEach((v,i) => near(v,
    (9*values[0][i]+3*values[1][i]+3*values[2][i]+values[3][i])/16))
}
// Compare all entries against a fresh tangential-field calculation.
// Explicitly project onto the reflected and transmitted ray bases.
const direct = oblique({...setup.device,...ray})
const ci = Math.cos(ray.angle_deg*Math.PI/180)
const ct = Math.sqrt(1-(Math.sin(ray.angle_deg*Math.PI/180)/1.3)**2)
for (const channel of ['r','t']) {
  const z = channel==='r' ? -ci : ct
  const factor = Math.sqrt((channel==='r' ? 1 : 1.3)*Math.abs(z)/ci)
  output[channel].forEach((row,i) => row.forEach((value,j) =>
    value.forEach((v,k) => near(v,direct[channel][i][j][k]*factor*(j ? 1 : ci)/(i ? 1 : z),0.0003))))
}
check(solve({table,wavelength_nm:535,angle_deg:20}).status==='outside')
const strict = solve({...setup,tolerance:1e-6})
check(solve({table:strict,...ray}).status==='unresolved')
check(solve({table:strict,wavelength_nm:534,angle_deg:21}).status==='exact_node')

// At an isotropic Brewster zero the reflected p phase has no meaning.
// Also separate interpolation power deficit from physical loss.
const brewster = Math.atan(1.5)*180/Math.PI
const clear = solve({...setup,device:{task:'film',substrate_n:1.5,layers:[]},
  angles_deg:[brewster-0.5,brewster+0.5]})
const b = solve({table:clear,wavelength_nm:532,angle_deg:brewster+0.2})
check(b.phase_rad.r[0][0]===null && b.phase_rad.r[1][0]===null)
near(b.loss[0][0][0],0)
check(b.interpolation_gap[0][0][0]>0)
const copy = JSON.parse(JSON.stringify(table))
copy.nodes[0][0].t[0][0] = [3,0]
for (const invalid of [copy,{...table,basis:'tangential'},{...table,angles_deg:[18,21]}]) {
  let rejected = false
  try { solve({table:invalid,...ray}) } catch (e) { rejected = true }
  check(rejected)
}

// All four corners, edge midpoints and center coincide after integer
// numbers of cycles in both dimensions. Edge probes distinguish the axes.
const air = {source:'synthetic',device:{task:'film',substrate_n:1,
  layers:[{n:1,thickness_nm:150000}]},wavelengths_nm:[500,1000],
  angles_deg:[0,2*Math.acos(0.8)*180/Math.PI]}
const aliased = solve(air).cells[0][0]
check(aliased.wavelength_midpoint<1e-10 && aliased.angle_midpoint<1e-10 &&
  aliased.wavelength>2 && aliased.angle>0.01 && aliased.status==='unresolved')
const clean = solve({...air,transmission_reference_n:1})
near(clean.cells[0][0].reference_span_cycles,258)
check(clean.cells[0][0].status==='sampled')

// 6*33461 cycles at 500 nm. Even the former off-axis interior
// holdout is within tolerance. At 625 nm the true phase is -2π/5.
const long = {...air,device:{...air.device,layers:[{n:1,thickness_nm:100383000}]},
  angles_deg:[0,0.0001]}
const raw = solve(long), old = raw.cells[0][0]
check(Math.max(old.wavelength_midpoint,old.angle_midpoint,old.interior)<raw.tolerance)
check(old.wavelength>1 && old.status==='unresolved')
const recovered = solve({...long,transmission_reference_n:1})
const held = {wavelength_nm:625,angle_deg:0}
const z = solve({table:recovered,...held}).t[0][0]
near(z[0],Math.cos(-2*Math.PI/5),1e-9)
near(z[1],Math.sin(-2*Math.PI/5),1e-9)
check(Math.hypot(z[0]-1,z[1])>1)
check(solve({table:raw,...held}).status==='unresolved')

// An independent reader derives cycles from geometry only. Add a matched
// spacer after the lossy converting layer to exercise all four t entries.
const spacer = {axis:[0,0,1],n_o:1.3,n_e:1.3,thickness_nm:150000}
const serialized = JSON.parse(JSON.stringify(solve({...setup,transmission_reference_n:1.3,
  device:{...setup.device,layers:[...setup.device.layers,spacer]}})))
check(serialized.schema==='os-photonics/jones-rt/2')
const through = solve({table:serialized,...ray})
check(through.status==='interpolated')
function phase(point) {
  const s = serialized.incident_n*Math.sin(point.angle_deg*Math.PI/180)
  return 2*Math.PI*serialized.reference_planes_nm[1]*
    Math.sqrt(serialized.transmission_reference_n**2-s*s)/point.wavelength_nm
}
for (const i of [0,1]) for (const j of [0,1]) {
  let x=0, y=0
  serialized.nodes.flat().forEach((node,k) => {
    const [a,b] = node.t[i][j], delta = phase(ray)-phase(node)
    const c=Math.cos(delta), s=Math.sin(delta), weight=[9,3,3,1][k]/16
    x+=weight*(a*c-b*s)
    y+=weight*(b*c+a*s)
  })
  near(x,through.t[i][j][0])
  near(y,through.t[i][j][1])
}
for (const bad of [{...air,transmission_reference_n:0.5},
  {table:{...clean,transmission_reference_n:1.1},...held},
  {table:{...clean,schema:table.schema},...held}]) {
  let rejected=false
  try { solve(bad) } catch { rejected=true }
  check(rejected)
}

// Internal round trips do not share the one-way reference delay.
const etalon = solve({...air,transmission_reference_n:1.5,
  device:{...air.device,layers:[{n:1.5,thickness_nm:150000}]}})
check(etalon.cells[0][0].status==='unresolved')
