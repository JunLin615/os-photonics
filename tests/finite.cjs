'use strict'

const finite = require('../os_photonics/finite.cjs')
const square = (n,index) => ({
  wavelength_nm:532, pitch_nm:160/n, indices:Array.from({length:n}, () => Array(n).fill(index))
})

function near(got, want, tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}

// No contrast. The cell centers have z = -40,+40 nm.
const empty = finite({...square(2,1.3), background_n:1.3})
near(empty.scattering_nm,0,0)
near(empty.Ey[0][0][1],-Math.sin(2*Math.PI*1.3*40/532),1e-14)

// Weak dielectric rectangle of width 80 nm and depth 160 nm, centered
// at x=+40 nm, z=0. Its Born transform is separable with a translation phase.
const delta = 1e-6
const k = 2*Math.PI/532
const sinc = x => Math.sin(x)/x
const strength = k*k*delta*80*160
function bornError(n) {
  const input = square(n,1)
  for (const row of input.indices) row.fill(Math.sqrt(1+delta),n/2)
  const result = finite(input)
  const side = result.far_field[32].F
  const factor = sinc(k*40)*sinc(k*80)
  near(result.far_field[0].F[0]/strength,1,2e-6)
  return Math.hypot(side[0]/strength-factor*Math.cos(k*40),
    side[1]/strength+factor*Math.sin(k*40))
}
const fine = bornError(8)
near(fine,0,0.005)
near(bornError(4)/fine,4,0.2)

// Loss and the forward optical theorem use independent observables.
const medium = square(4,[1.5,0.04])
const lossy = finite({...medium,angle_deg:23,background_n:1.1})
near(lossy.balance_error_nm,0,1e-10)
if (!(lossy.extinction_nm>lossy.absorption_nm && lossy.absorption_nm>0)) {
  throw new Error('Require scattering and passive absorption')
}
const coarse = finite({...medium,directions:4})
const convergedAngles = finite(medium)
if (!(Math.abs(coarse.balance_error_nm)>0.01)) throw new Error('Expected angular aliasing')
near(convergedAngles.balance_error_nm,0,1e-10)
const s2 = finite(square(2,[1.5,0.04])).scattering_nm
const s4 = convergedAngles.scattering_nm
const s8 = finite(square(8,[1.5,0.04])).scattering_nm
near((s2-s4)/(s4-s8),4,1)
near(s8,162.276165,1e-5)

for (const changes of [{pitch_nm:0},{indices:[[1],[1,2]]},{indices:[[[1,-1]]]},
  {directions:1},{pitch_nm:2000}]) {
  let rejected = false
  try { finite({...medium,...changes}) } catch (e) { rejected = e instanceof RangeError }
  if (!rejected) throw new Error('Expected rejection')
}

// TM internal electrostatic field of a dielectric cylinder with
// background index nb is 2 nb²/(n²+nb²) times the incident field.
{
  const solve=(index,angle_deg=0,pitch_nm=0.001)=>finite({indices:[[index]],
    background_n:1.2,polarization:'TM',pitch_nm,wavelength_nm:532,angle_deg})
  const cylinder=solve(1.8,30)
  const ratio=2/(1+1.5**2)
  near(cylinder.Ex[0][0][0],ratio*Math.cos(Math.PI/6),1e-8)
  near(cylinder.Ez[0][0][0],-ratio/2,1e-8)
  const point=solve([1.8,0.04],0,20)
  near(point.far_field[32].differential_nm_per_rad,0,1e-25)
  near(point.far_field[64].F[1],-point.far_field[0].F[1],1e-14)
  near(point.balance_error_nm,0,1e-13)
  // Rotate a lossy dimer through 90 degrees together with its drive.
  const run=(indices,angle_deg)=>finite({indices,angle_deg,pitch_nm:22,
    wavelength_nm:532,polarization:'TM'})
  const a=run([[1.5,[1.3,0.03]]],27)
  const b=run([[[1.3,0.03]],[1.5]],117)
  near(a.absorption_nm,b.absorption_nm,1e-12)
  a.far_field.forEach(({F},i)=>F.forEach((x,j)=>near(x,b.far_field[(i+32)%128].F[j],1e-12)))
}
