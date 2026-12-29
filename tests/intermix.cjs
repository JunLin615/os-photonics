'use strict'

const solve = require('../os_photonics/intermix.cjs')
const film = require('../os_photonics/film.cjs')
const yee = require('../os_photonics/yee.cjs')
function near(a,b,tol=1e-11) {
  if (!(Math.abs(a-b)<=tol)) throw new Error('Got '+a+', expected '+b)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected intermix response')
}

const base = {stack:{polarization:'s',substrate_n:1.5,layers:[
  {n:1.45,thickness_nm:90},{n:[2.1,0.02],thickness_nm:60}]},
  wavelengths_nm:[532],transition_nm:[20]}
const mixed = solve(base)
const test = mixed.results[0]
check(mixed.status==='within_limits' && mixed.diffuse_scatter===null)
near(mixed.geometry.total_nm,150)
near(test.material_A[0],0)
near(test.material_A[1],test.A)
check(test.transition_A[0]>0 && test.delta.R<0 && test.delta.T>0)
near(test.delta.R+test.delta.T+test.delta.A,0)
const unresolved = solve({...base,max_slices:4})
check(unresolved.status==='unresolved')
near(test.change.r/mixed.history.at(-2).worst,0.25,1e-4)
const sharp = solve({...base,transition_nm:[0]})
near(sharp.results[0].delta.R,0,0)
check(sharp.history.length===1)

// Identical optical materials remove the interface for any exchange width.
for (const profile of ['linear','cosine']) {
  const n = [1.63,0.04]
  const stack = {polarization:'p',angle_deg:41,substrate_n:1.2,
    layers:[40,20,70].map(thickness_nm => ({n,thickness_nm}))}
  const result = solve({...base,stack,profile,transition_nm:[10,30]})
  const ref = film({...stack,wavelength_nm:532,layers:[{n,thickness_nm:130}]})
  near(result.geometry.core_nm[1],0)
  result.geometry.represented_nm.forEach((v,i) => near(v,stack.layers[i].thickness_nm))
  const r = result.results[0]
  near(r.material_A.reduce((x,y) => x+y,0),ref.A)
  near(r.R,ref.R)
  near(r.T,ref.T)
  for (let j=0; j<2; j++) near(r.r[j],ref.r[j])
}

// Independently approximate the linear permittivity ramp with four
// 10 nm plateaus in a time-domain Yee grid (5 nm fine spacing).
const smooth = solve({stack:{polarization:'s',substrate_n:1.4,layers:[
  {n:1.2,thickness_nm:80},{n:1.7,thickness_nm:60}]},wavelengths_nm:[500],
  transition_nm:[40],max_slices:256})
const transient = yee({wavelength_nm:500,substrate_n:1.4,spacing_nm:10,
  layers:[{n:1.2,thickness_nm:60},...Array.from({length:4},(_,i) =>
    ({n:Math.sqrt(1.2**2+(1.7**2-1.2**2)*(i+0.5)/4),thickness_nm:10})),
  {n:1.7,thickness_nm:40}]})
const target = smooth.results[0]
near(target.A,0)
near(target.R,transient.R,0.0005)
check(Math.abs(target.delta.R)>0.004)
for (const key of ['r','t']) for (let j=0; j<2; j++) near(target[key][j],transient[key][j],0.0012)

const table = {source:'synthetic',samples:[[500,1.7,0.01],[600,1.9,0.03]]}
const stack = {...base.stack,polarization:'p',angle_deg:40,
  layers:[{n:table,thickness_nm:90},base.stack.layers[1]]}
const resolved = solve({...base,stack,wavelengths_nm:[510,550,590],profile:'cosine',max_slices:256})
check(resolved.status==='within_limits' && resolved.sources[0]===table.source)
near(resolved.results[1].indices[0][0],1.8)
for (const r of resolved.results) {
  near(r.loss_partition_error,0)
  near(r.balance_error,0)
  check(r.material_A.every(a => a>0))
}
for (const bad of [{transition_nm:[130]},{transition_nm:[-1]},{transition_nm:[]},
  {profile:'roughness'},{stack,wavelengths_nm:[610]}]) {
  let rejected = false
  try { solve({...base,...bad}) } catch (e) { rejected = true }
  check(rejected)
}
