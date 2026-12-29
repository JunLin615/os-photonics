'use strict'

const solve = require('../os_photonics/polarchain.cjs')
const legacy = require('../os_photonics/stokes.cjs')
const vector = require('../os_photonics/vectororders.cjs')
const beam = require('../os_photonics/orderbeam.cjs')
function near(a,b,tol=1e-11) {
  if (!(Math.abs(a-b)<=tol)) throw new Error('Got '+a+', expected '+b)
}
function same(a,b) {
  a.forEach((v,i) => near(v,b[i]))
}
const port = {wavelength_nm:532,index:1,unit:'W',direction:[0,0,1],
  p_axis:[1,0,0],s_axis:[0,1,0],v_convention:'p_conj_s'}
const source = {...port,stokes_W:[2,0,0.8,1.2]}
const rotated = {...port,p_axis:[0,1,0],s_axis:[-1,0,0],v_convention:'conj_p_s'}
const converted = solve({source,receiver:rotated})
same(converted.output.stokes_W,[2,0,-0.8,-1.2])
same(solve({source:converted.output,receiver:port}).output.stokes_W,source.stokes_W)

// The legacy fixed tangential reflected basis has negative handedness.
// Both V encoding and the physical p reversal must be handled.
const theta = 25*Math.PI/180, c = Math.cos(theta), s = Math.sin(theta)
const incident = {...source,direction:[s,0,c],p_axis:[c,0,-s]}
const crystal = {task:'oblique',wavelength_nm:532,substrate_n:1.4,angle_deg:25,
  layers:[{axis:[1,2,1],thickness_nm:160,n_o:[1.4,0.01],n_e:1.7}]}
const ref = legacy({...crystal,stokes_W:source.stokes_W})
for (const side of ['R','T']) {
  const back = side==='R'
  const x = back ? s : s/1.4, z = Math.sqrt(1-x*x)
  const receiver = {...port,index:back ? 1 : 1.4,direction:[x,0,back ? -z : z],
    p_axis:[z,0,back ? x : -x]}
  const out = solve({source:incident,stages:[{device:crystal,side}],receiver}).output
  near(out.handedness,back ? -1 : 1)
  same(out.stokes_W,back ? ref.reflected_W : ref.transmitted_W)
}

const stages = [
  {device:{task:'film',wavelength_nm:532,substrate_n:1.3,
    layers:[{n:1.7,thickness_nm:80}]},side:'T'},
  {device:{task:'anisotropic',wavelength_nm:532,incident_n:1.3,substrate_n:1,
    layers:[{n_u:1.6,n_v:1.4,axis_deg:27,thickness_nm:200}]},side:'T'},
  {device:{task:'vectororders',wavelength_nm:532,period_nm:700,thickness_nm:100,
    indices:[[1.5,1,1],[1,1.5,1],[1,1,1]],slices:16},side:'T',m:1,n:0}
]
const chain = solve({source,stages})
const before = chain.path[1].output
const stokes = before.stokes_W.map(v => v/before.stokes_W[0])
const order = vector({...stages[2].device,stokes}).orders.find(o =>
  o.side==='T' && o.m===1 && o.n===0)
same(chain.output.stokes_W,order.stokes.map(v => v*before.stokes_W[0]))
near(chain.output.direction[0],0.76)
near(chain.output.stokes_W[0],0.0090973576987)
const follow = {device:{task:'film',wavelength_nm:532,substrate_n:1},side:'T',
  frame_axes:[order.p_axis,order.s_axis,order.direction],distance_nm:133}
const onward = solve({source:chain.output,stages:[follow]})
same(onward.output.stokes_W,chain.output.stokes_W)
same(onward.jones[0][0],[0,1])

const grating = {task:'orderbeam',wavelength_nm:532,period_nm:700,thickness_nm:80,
  ridge_n:1.5,groove_n:1,fill:0.4,harmonics:2,slices:32}
const saved = solve({source,stages:[{device:grating,side:'R',m:1,n:0}]})
const scalar = beam({...grating,stokes:[1,0,0.4,-0.6],cone:{axis:[0,0,-1],na:1}})
same(saved.output.stokes_W,scalar.orders.find(o =>
  o.side==='R' && o.m===1).stokes.map(v => 2*v))

for (const bad of [
  {source:{...source,unit:'W/m'}},{source:{...source,v_convention:undefined}},
  {source:{...source,index:1.2}},{source:{...source,wavelength_nm:600}},
  {source:{...source,direction:[0,0,-1]}},{source:{...source,p_axis:[0,0,1]}},
  {stages:[{device:grating,side:'T',m:2,n:0}]},
  {stages:[{...stages[0],frame_axes:[[0,1,0],[1,0,0],[0,0,1]]}]},
  {stages:[{device:{task:'cylinder',wavelength_nm:532},side:'R'}]},
  {source:{...source,index:1.5,direction:[0.8,0,0.6],p_axis:[0.6,0,-0.8]},
    stages:[{device:{task:'film',incident_n:1.5,substrate_n:1,wavelength_nm:532,
      angle_deg:Math.asin(0.8)*180/Math.PI},side:'T'}]}
]) {
  let rejected = false
  try { solve({source,stages:[stages[0]],...bad}) } catch (e) { rejected = true }
  if (!rejected) throw new Error('Accepted incompatible ports')
}
