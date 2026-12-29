'use strict'

const cellheat = require('../os_photonics/cellheat.cjs')
const input = {
  source:'synthetic',
  device:{wavelength_nm:532,pitch_nm:20,indices:[[1.5,[1.5,0.04]],[1,1.5]]},
  irradiance_W_m2:1e6,width_m:0.001,
  origin_m:[0,0,0],axes_bench:[[1,0,0],[0,1,0],[0,0,1]]
}
const run = changes => cellheat({...input,...changes})

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}
function point(got,want) {
  want.forEach((x,i) => near(got[i],x,1e-17))
}

const result = run({})
near(result.heat.total_W,6.35209097261842e-7,1e-18)
near(result.heat.power_W[1],result.heat.total_W,1e-21)
near(result.mapping_error_W,0,1e-20)
near(result.balance_error_W,0,1e-20)
point(result.centroid_m,[1e-8,0,-1e-8])

// x -> bench y, y -> bench z, z -> bench x. Check sample order and
// split the only absorbing cell uniformly over four invariant strips.
const rotated = {
  axes_bench:[[0,1,0],[0,0,1],[1,0,0]], origin_m:[0.01,-0.02,0.03],
  width_samples:4
}
const mapped = run(rotated)
point(mapped.heat.points_m[4],[0.01-1e-8,-0.02+1e-8,0.03-0.000375])
point(mapped.centroid_m,[0.01-1e-8,-0.02+1e-8,0.03])
near(mapped.heat.power_W[4],result.heat.total_W/4,1e-21)
near(mapped.mapping_error_W,0,1e-20)
const projected = run({...rotated,sheet_z_m:1e-8})
point(projected.centroid_m,[0.01+1e-8,-0.02+1e-8,0.03])
near(projected.max_projection_m,2e-8,1e-22)
near(projected.heat.total_W,result.heat.total_W,1e-21)
near(run({width_m:0.002,irradiance_W_m2:3e6}).heat.total_W,6*result.heat.total_W,1e-20)
if (run({irradiance_W_m2:0}).centroid_m!==null) throw new Error('Undefined centroid expected')

// In a weakly absorbing, index-matched cell E approaches the incident
// wave. Integrated heat approaches intensity times volume times 4πκ/λ.
const kappa = 1e-7
const weak = run({device:{wavelength_nm:532,pitch_nm:20,indices:[[[1,kappa]]]}})
const limit = 1e6*0.001*(20e-9)**2*(4*Math.PI*kappa/532e-9)
near(weak.heat.total_W/limit,1,1e-7)

for (const bad of [{source:''},{irradiance_W_m2:-1},{width_samples:0},
  {axes_bench:[[1,0,0],[0,1,0],[0,0,-1]]},{axes_bench:[[1,0,0],[1,0,0],[0,0,1]]},
  {device:{...input.device,directions:4}}]) {
  let rejected = false
  try { run(bad) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Expected rejection for '+JSON.stringify(bad))
}
