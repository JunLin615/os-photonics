'use strict'

const cylinder = require('../os_photonics/cylinder.cjs')
const finite = require('../os_photonics/finite.cjs')

function near(x,y,tol) {
  if (!(Math.abs(x-y)<=tol)) throw new Error('Got '+x+', expected '+y)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected cylinder diagnostics')
}
const base = {wavelength_nm:532,radius_nm:50,n:[1.5,0.04],angle_deg:30,directions:128}
for (const polarization of ['TE','TM']) {
  // A small disk has scalar and transverse electrostatic polarizabilities
  // pi a² (eps-1) and 2 pi a² (eps-1)/(eps+1), respectively.
  const tiny = cylinder({...base,n:1.5,angle_deg:0,polarization,radius_nm:0.1})
  const x = tiny.size_parameter
  const F = Math.PI*x*x*1.25*(polarization==='TE' ? 1 : 2/3.25)
  near(tiny.forward.F[0]/F,1,1e-5)
  near(tiny.far_field[64].F[0]/F,polarization==='TE' ? 1 : -1,1e-5)
  near(tiny.absorption_nm,0,1e-25)

  // First Born at ka=1, observation 60° and momentum transfer 1/a.
  // The normalized disk transform 2 J1(1) is the series below.
  const delta = 1e-6
  const born = cylinder({...base,n:Math.sqrt(1+delta),radius_nm:532/(2*Math.PI),
    polarization,angle_deg:0,directions:120})
  let transform = 1, term = 1
  for (let j=1; j<=12; j++) {
    term *= -1/(4*j*(j+1))
    transform += term
  }
  const expectation = Math.PI*delta*transform*(polarization==='TE' ? 1 : 0.5)
  near(born.far_field[20].F[0]/expectation,1,2e-6)
  near(born.far_field[20].F[1]/expectation,0,2e-6)

  const sample = {...base,polarization,radius_nm:320,background_n:1.2}
  const direct = cylinder(sample)
  const rotated = cylinder({...sample,angle_deg:120,max_order:direct.max_order+4})
  check(direct.absorption_nm>0)
  near(direct.balance_error_nm,0,1e-9)
  near(direct.angular_error_nm,0,1e-9)
  near(direct.extinction_nm,direct.forward.F[1]*532/(2*Math.PI*1.2),1e-10)
  for (const key of ['scattering_nm','extinction_nm','absorption_nm']) {
    near(direct[key],rotated[key],1e-10)
  }
  for (let i=0; i<128; i++) {
    const a = direct.far_field[i], b = rotated.far_field[(i+32)%128]
    a.F.forEach((v,j) => near(v,b.F[j],1e-10))
  }
  const sparse = cylinder({...sample,directions:4})
  near(sparse.scattering_nm,direct.scattering_nm,0)
  check(Math.abs(sparse.angular_error_nm)>1 && sparse.warnings.includes('angular_aliasing_possible'))
  check(cylinder({...sample,max_order:1}).warnings.includes('check_order_truncation'))
  near(cylinder({...sample,n:1.2}).scattering_nm,0,1e-20)
}

// Center inclusion followed by a uniform pitch correction for equal area.
function disk(input,N) {
  let count = 0
  const axis = Array.from({length:N},(_,j) => 2*j+1-N)
  const indices = axis.map(z => axis.map(x => {
    if (x*x+z*z>N*N) return 1
    count++
    return input.n
  }))
  return finite({...input,indices,pitch_nm:input.radius_nm*Math.sqrt(Math.PI/count)})
}
const target = cylinder(base)
const coarse = disk(base,4), fine = disk(base,8)
for (const key of ['extinction_nm','scattering_nm','absorption_nm']) {
  near(fine[key]/target[key],1,0.002)
  check(Math.abs(fine[key]-target[key])<Math.abs(coarse[key]-target[key]))
}
for (const [i,f] of fine.far_field.entries()) {
  near(Math.hypot(...f.F.map((v,j) => v-target.far_field[i].F[j])),0,0.0023)
}
for (const bad of [{n:[1,-0.1]},{radius_nm:800},{polarization:'p'},{max_order:29}]) {
  let rejected = false
  try { cylinder({...base,...bad}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}

// With no contrast the total field is a plane wave. Check phase and
// Maxwell curl signs at the origin, off-axis inside and in the exterior.
const Z0 = 376.730313668
const coords = [[0,0],[12,-16],[60,20]]
for (const polarization of ['TE','TM']) {
  const te = polarization==='TE'
  const nb = 1.2, Z = Z0/nb
  const uniform = cylinder({...base,polarization,n:nb,background_n:nb,points_nm:coords,max_order:18})
  for (const point of uniform.points) {
    const [x,z] = point.position_nm
    const phase = 2*Math.PI*nb*(0.5*x+Math.sqrt(0.75)*z)/532
    const E = te ? [0,1,0] : [Z*Math.sqrt(0.75),0,-0.5*Z]
    const H = te ? [-Math.sqrt(0.75)/Z,0,0.5/Z] : [0,1,0]
    for (let i=0; i<3; i++) for (const [j,v] of [Math.cos(phase),Math.sin(phase)].entries()) {
      near(point.E_V_m[i][j],E[i]*v,1e-10)
      near(point.H_A_m[i][j],H[i]*v,1e-12)
    }
    near(point.loss_per_nm,0,0)
  }
  const options = {...base,polarization,points_nm:[[0,0],[30,40],[0,-65]],radial_nodes:16}
  const result = cylinder(options)
  const [center,edge,outside] = result.points
  check(center.region==='interior' && edge.region==='boundary' && outside.region==='exterior')
  check(center.loss_per_nm>0 && edge.loss_per_nm>0 && outside.loss_per_nm===0)
  near(center.loss_W_m3/result.incident_irradiance_W_m2,center.loss_per_nm*1e9,1e-8)
  near(result.area_absorption_nm,result.absorption_nm,1e-10)
  // Unit tangent = (0.8,0,-0.6), plus the invariant y axis.
  for (const key of ['E_V_m','H_A_m']) for (let j=0; j<2; j++) {
    const inner = edge[key], outer = edge.exterior_limit[key]
    near(inner[1][j],outer[1][j],1e-11)
    near(0.8*inner[0][j]-0.6*inner[2][j],0.8*outer[0][j]-0.6*outer[2][j],1e-8)
  }
  if (te) {
    const field = disk(base,7).Ey[3][3]
    for (let j=0; j<2; j++) near(field[j],center.E_V_m[1][j],0.0013)
  }
  const large = {...options,radius_nm:260,background_n:1.1}
  const coarseArea = cylinder({...large,radial_nodes:2})
  const fineArea = cylinder(large)
  check(Math.abs(coarseArea.area_error_nm)>0.01)
  near(fineArea.area_error_nm,0,1e-8)
}
for (const bad of [{points_nm:[[1000,0]]},{points_nm:[[0]]},{radial_nodes:1}]) {
  let rejected = false
  try { cylinder({...base,...bad}) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}
