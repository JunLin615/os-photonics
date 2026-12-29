'use strict'

const iterate=require('../os_photonics/voxeliter.cjs')
const mie=require('../os_photonics/mie.cjs')
const base={wavelength_nm:532,polar_nodes:8,azimuth_nodes:16}
const radius_nm=50

function check(pass) { if (!pass) throw Error('sphere comparison failed') }
function close(x,y,tol) { if (!(Math.abs(x-y)<=tol)) throw Error(x+' != '+y) }
function solve(input) {
  const result=iterate({...base,...input})
  check(result.status==='converged')
  return result
}

function trial(n,d=4) {
  const sphere={radius_nm,n,diameter_cells:d}
  const ref=mie({...base,n,radius_nm})
  const cells=[]
  for (let i=0;i<d;i++) for (let j=0;j<d;j++) for (let k=0;k<d;k++) {
    const ijk=[i,j,k]
    if (ijk.reduce((s,v)=>s+(2*v+1-d)**2,0)<=d*d) cells.push({ijk,n})
  }
  const pitch_nm=radius_nm*Math.cbrt(4*Math.PI/(3*cells.length))
  const stair=solve({cells,pitch_nm,origin_nm:Array(3).fill((1-d)*pitch_nm/2)})
  const partial=solve({sphere})
  const errors=r=>({count:r.budget.cells,
    scattering:r.scattering_nm2/ref.scattering_nm2-1,
    absorption:r.absorption_nm2/ref.absorption_nm2-1,
    extinction:r.extinction_nm2/ref.extinction_nm2-1})
  return {stair:errors(stair),partial:errors(partial)}
}

const weak=trial([1.05,.001]), medium=trial([1.5,.01]), high=trial([2,.1])
for (const {stair,partial} of [weak,medium,high]) {
  check(Math.abs(partial.scattering)<Math.abs(stair.scattering)/3)
}
check(Math.abs(weak.partial.absorption)<.0001)
check(Math.abs(medium.partial.absorption)<.004)
// Counterexample: improved scattering does not imply improved absorption.
check(Math.abs(high.partial.absorption)>3*Math.abs(high.stair.absorption))

const sphere={n:[1.5,.01],radius_nm,diameter_cells:4}
const result=solve({sphere})
const geom=result.sphere
close(geom.occupied_nm3,4*Math.PI*radius_nm**3/3,1e-7)
close(geom.mean_square_radius_nm2,.6*radius_nm**2,1e-8)
close(geom.cell_l1_error_nm2,0,1e-10)
let total=0
for (const m of result.moments) {
  check(Math.hypot(...m.center_nm)<radius_nm && Math.hypot(...m.material_centroid_nm)<radius_nm)
  check(m.fill_fraction>0 && m.fill_fraction<=1 && m.absorption_nm2>0)
  total+=m.material_volume_nm3*m.absorption_density_per_nm
}
close(total,result.absorption_nm2,1e-10)
close(total,result.extinction_nm2-result.scattering_nm2,1e-6)
const fine=solve({sphere:{...sphere,order:24}})
close(fine.absorption_nm2,result.absorption_nm2,1e-6)
close(fine.scattering_nm2,result.scattering_nm2,1e-6)
check(iterate({...base,sphere,max_cells:63}).status==='over_budget')
check(iterate({...base,sphere,max_iterations:0}).status==='iteration_limit')
close(solve({sphere:{...sphere,n:1.5}}).absorption_nm2,0,0)

// Electrostatic sphere in a host. Each material part sees E=3/(eps+2).
const nb=1.2,wavelength_nm=5e5
const small=solve({sphere,background_n:nb,wavelength_nm,rtol:1e-12})
const real=(1.5**2-.01**2)/nb**2, imag=2*1.5*.01/nb**2
const density=2*Math.PI*nb/wavelength_nm*imag*9/((real+2)**2+imag**2)
for (const m of small.moments) close(m.absorption_density_per_nm/density,1,2e-5)

if (typeof process!=='undefined' && process.argv.includes('--table')) {
  console.log(JSON.stringify({weak,medium,high}))
  for (const d of [3,5,6]) console.log(JSON.stringify({d,...trial(sphere.n,d)}))
}
