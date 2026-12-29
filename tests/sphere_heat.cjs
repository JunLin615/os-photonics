'use strict'
const heat=require('../os_photonics/voxelheat.cjs')
const map=require('../os_photonics/volumegrid.cjs')
const R=50e-9
const device={task:'voxeliter',wavelength_nm:532,
  sphere:{radius_nm:50,n:[1.5,.01],diameter_cells:3}}
const optical={device,source:'synthetic',irradiance_W_m2:1e6,
  origin_m:[0,0,0],axes_bench:[[1,0,0],[0,1,0],[0,0,1]]}
const grid={frame:'bench',origin_m:[-R,-R,-R],shape:[2,2,2],spacing_m:[R,R,R]}
function check(ok) { if (!ok) throw Error('partial-volume sphere assertion failed') }
function near(a,b,tol=1e-12) {
  if (!(Math.abs(a-b)<=tol)) throw Error(a+' vs '+b)
}
const result=heat(optical), v=result.volume
check(result.status==='volume_only' && v.geometry==='sphere_parts')
check(!('cell_volume_m3' in v) && !('edges_m' in v))
const volume=4*Math.PI*R**3/3
near(v.occupied_m3/volume,1)
near(v.material_volume_m3.reduce((s,V,i)=>s+V*v.density_W_m3[i],0)/v.total_W,1)
near(result.extinction_W-result.scattering_W,v.total_W,1e-18)
check(v.material_volume_m3[0]<v.material_volume_m3[13])
check(Math.abs(v.optical_shift_m[2])>1e-12)

// Odd optical diameter. Cells intersecting a symmetry plane split exactly
// in half along that axis. The central cube reaches all eight receivers.
const out=map({optical,grid,weights:true})
check(out.status==='mapped'&&out.transfer[13].length===8)
near(out.source_volume_m3/volume,1)
near(out.mapped_volume_m3/volume,1)
near(out.mapped_W/v.total_W,1)
near(out.geometry_l1_error_m3/volume,0,1e-8)
const expected=Array(8).fill(0)
for (const [s,ijk] of v.ijk.entries()) {
  const actual=Array(8).fill(0)
  for (const [idx,f] of out.transfer[s]) actual[idx]=f
  for (let q=0;q<8;q++) {
    const w=ijk.reduce((f,t,j)=>f*(t===1 ? .5:Number((t===2)===Boolean(q&(1<<j)))),1)
    near(actual[q],w)
    expected[q]+=w*v.power_W[s]
  }
}
for (let q=0;q<8;q++) {
  near(out.receiver_material_volume_m3[q]/volume,1/8)
  near(out.grid.generation_W_m3[q]*R**3/expected[q],1)
}
for (let j=0;j<3;j++) {
  const z=expected.reduce((s,w,i)=>s+w*(i&(1<<j) ? .5:-.5)*R,0)/v.total_W
  near(out.mapped_centroid_m[j],z,1e-21)
  near(out.shift_m[j],z-v.centroid_m[j],1e-21)
}

// Off-center receiver plane x=R/2. The missing spherical cap has
// height R/2 and volume pi*h²*(R-h/3), i.e. 5/32 of the ball.
const clipped=map({optical,grid:{...grid,shape:[1,1,1],spacing_m:[1.5*R,2*R,2*R]}})
check(clipped.status==='incomplete' && clipped.grid===null)
near(clipped.unmapped_volume_m3/volume,5/32)
near((clipped.mapped_W+clipped.unmapped_W)/v.total_W,1)
const fine=map({optical,grid:{...grid,shape:[8,8,8],spacing_m:Array(3).fill(R/4)}})
check(fine.status==='mapped' && Math.abs(fine.shift_m[2])<.1*Math.abs(out.shift_m[2]))
near(fine.mapped_W/v.total_W,1)
const turned=map({optical:{...optical,axes_bench:[[0,0,1],[0,1,0],[-1,0,0]]},grid})
turned.grid.generation_W_m3.forEach((value,i)=>near(value*R**3/expected[(i%2)?0:4],1))
const dark=map({optical:{...optical,irradiance_W_m2:0},grid})
check(dark.mapped_W===0 && dark.shift_m===null)
near(dark.mapped_volume_m3/volume,1)
check(map({optical:{...optical,device:{...device,max_cells:8}},grid}).grid===null)
for (const bad of [{sheet_z_m:0},{device:{...device,cells:[]}},
  {device:{...device,task:'voxel'}},
  {device:{task:'voxeliter',pitch_nm:20,wavelength_nm:532,
    cells:[{ijk:[0,0,0],n:1.5,fill_fraction:.2}]}}]) {
  let rejected=false
  try { heat({...optical,...bad}) } catch (e) { rejected=e instanceof RangeError }
  check(rejected)
}
