'use strict'

const solve = require('../os_photonics/crystalfocus.cjs')
const focus = require('../os_photonics/focus.cjs')
const film = require('../os_photonics/film.cjs')
const grid = (x,y=0) => Array.from({length:2},() => Array.from({length:8},() => [x,y]))
const base = {wavelength_nm:532,n:1,na:0.7,focal_length_nm:10000,
  ex:grid(1),ey:grid(0),points_nm:[[0,0,0],[130,-85,100]]}
const layer = {n_o:1.4,n_e:1.7,axis:[1,1,0],thickness_nm:420}
const yAnalyzer = [[0,0],[1,0],[0,0]]
function near(a,b,tol=1e-10) {
  if (!(Math.abs(a-b)<=tol)) throw new Error('Got '+a+', expected '+b)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected focal response')
}

// A matched slab must not add angle-dependent phase to the reference focus.
const complex = {...base,ey:grid(0.3,0.7),n:1.2,na:1.05}
const empty = focus(complex)
const matched = solve({...complex,stack:{layers:[{...layer,n_e:1.2,n_o:1.2}]}})
for (const [i,sample] of matched.samples.entries()) {
  for (const key of ['e_v_m','h_a_m','poynting_w_m2']) {
    sample[key].flat().forEach((v,j) => near(v,empty.samples[i][key].flat()[j],1e-9))
  }
}
near(matched.transmitted_W/empty.pupil_power_w,1)

// Compare every ray of an isotropic absorbing plate against scalar
// s,p recursion. The local reflected p sign is reversed exactly once.
const index = [1.6,0.02]
const iso = solve({...base,return_rays:true,
  stack:{layers:[{...layer,n_e:index,n_o:index}]}})
for (const ray of iso.rays) {
  const angle_deg = -Math.acos(ray.direction[2])*180/Math.PI
  for (const [i,polarization] of ['p','s'].entries()) {
    const ref = film({wavelength_nm:532,substrate_n:1,angle_deg,polarization,
      layers:[{n:index,thickness_nm:420}]})
    for (let j=0; j<2; j++) {
      near(ray.t[i][i][j],ref.t[j])
      near(ray.r[i][i][j],(i ? 1 : -1)*ref.r[j])
      near(ray.t[i][1-i][j],0)
    }
  }
}
check(iso.remainder_W>0)
near(Math.hypot(...iso.samples[0].e_v_m[1]),0)

// A strong rotated crystal transfers appreciable power to the crossed
// electric probe. Rotate the entire experiment and preserve complex signs.
const test = solve({...base,stack:{layers:[layer]},analyzer:yAnalyzer})
near(test.remainder_W/test.incident_W,0)
near(test.samples[0].analyzed_V2_m2,318.8668107637,1e-7)
const rotated = solve({...base,ex:grid(0),ey:grid(1),
  points_nm:base.points_nm.map(([x,y,z]) => [-y,x,z]),
  stack:{layers:[{...layer,axis:[-1,1,0]}]},analyzer:[[-1,0],[0,0],[0,0]]})
near(rotated.transmitted_W/test.transmitted_W,1)
rotated.samples.forEach((s,i) => {
  near(s.analyzed_V2_m2,test.samples[i].analyzed_V2_m2,1e-8)
  for (const key of ['e_v_m','h_a_m']) {
    for (let j=0; j<2; j++) {
      near(s[key][0][j],-test.samples[i][key][1][j])
      near(s[key][1][j],test.samples[i][key][0][j])
      near(s[key][2][j],test.samples[i][key][2][j])
    }
  }
})
for (const bad of [{stack:{layers:[],substrate_n:1.5}},{analyzer:grid(1)},
  {stack:{layers:[{...layer,axis:[0,0,0]}]}}]) {
  let rejected = false
  try { solve({...base,stack:{layers:[]},...bad}) } catch (e) { rejected = true }
  check(rejected)
}
