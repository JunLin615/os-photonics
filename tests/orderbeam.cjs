'use strict'

const solve = require('../os_photonics/orderbeam.cjs')
const film = require('../os_photonics/film.cjs')

function near(value,target,tol=1e-10) {
  if (!(Math.abs(value-target)<=tol)) throw new Error('Got '+value+', expected '+target)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected order or polarization')
}

// Independent film reference uses fixed tangential electric components.
const n = [1.69,0.03], thickness_nm = 90
const input = {wavelength_nm:532,period_nm:260,angle_deg:-31,substrate_n:1.42,
  thickness_nm,ridge_n:n,groove_n:n,fill:0.4,harmonics:0,slices:512,
  stokes:[1,0.2,0.5,-0.4],cone:{axis:[0,0,-1],na:1}}
const result = solve(input)
const slab = polarization => film({...input,polarization,layers:[{n,thickness_nm}]})
const p = slab('p'), s = slab('s')
near(result.R,0.6*p.R+0.4*s.R,3e-6)
near(result.T,0.6*p.T+0.4*s.T,3e-6)
near(result.A,0.6*p.A+0.4*s.A,3e-6)
near(result.collection.power,result.R)
for (const order of result.orders) {
  const reflected = order.side==='R'
  const field = reflected ? 'r' : 't'
  const ci = Math.cos(input.angle_deg*Math.PI/180)
  const cz = order.direction[2]
  const f = Math.sqrt((reflected ? 1 : input.substrate_n)*Math.abs(cz)/ci)
  const [a,b] = p[field].map(x => x*f*ci/cz)
  const [c,d] = s[field].map(x => x*f)
  near(order.jones.p[0],a,5e-6)
  near(order.jones.p[1],b,5e-6)
  near(order.jones.s[0],c,5e-6)
  near(order.jones.s[1],d,5e-6)
  const re = a*c+b*d, im = a*d-b*c
  near(order.stokes[2],0.5*re+0.4*im,5e-6)
  near(order.stokes[3],0.5*im-0.4*re,5e-6)
}

const patterned = {...input,period_nm:820,groove_n:1.08,harmonics:3,slices:36,
  angle_deg:17,stokes:[1,0,0,1],cone:{axis:[0,0,1],na:1.42}}
const before = solve(patterned)
const after = solve({...patterned,shift_nm:patterned.period_nm/4})
near(before.collection.power,before.T)
near(before.balance_error,0)
for (const [i,o] of before.orders.entries()) {
  const moved = after.orders[i]
  const phase = -o.m*Math.PI/2
  for (const pol of ['p','s']) {
    const [a,b] = o.jones[pol]
    near(moved.jones[pol][0],a*Math.cos(phase)-b*Math.sin(phase))
    near(moved.jones[pol][1],a*Math.sin(phase)+b*Math.cos(phase))
  }
  near(Math.hypot(...o.stokes.slice(1)),o.power)
  o.stokes.forEach((v,j) => near(moved.stokes[j],v))
}
const selected = before.orders.find(o => o.side==='T' && o.m===-1)
check(selected.power>1e-4)
const picked = solve({...patterned,cone:{axis:selected.direction,na:0.01}})
near(picked.collection.power,selected.power)
check(picked.collection.accepted.length===1 && picked.collection.accepted[0]===-1)
const empty = solve({...patterned,cone:{axis:[0,0.6,0.8],na:0.1}})
near(empty.collection.power,0)
for (const bad of [{harmonics:0},{stokes:[1,1,1,0]},{cone:{axis:[0,0,-1],na:1.2}}]) {
  let rejected = false
  try { solve({...patterned,...bad}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}
