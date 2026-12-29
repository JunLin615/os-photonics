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
