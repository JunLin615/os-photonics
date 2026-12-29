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
