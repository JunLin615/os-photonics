'use strict'

const voxelheat = require('../os_photonics/voxelheat.cjs')
const device = {wavelength_nm:532,pitch_nm:20,
  cells:[{ijk:[0,0,0],n:[1.5,0.02]},{ijk:[0,0,1],n:[1.4,0.01]}]}
const input = {device,source:'synthetic',irradiance_W_m2:1e6,
  origin_m:[0,0,0],axes_bench:[[1,0,0],[0,1,0],[0,0,1]]}
const run = changes => voxelheat({...input,...changes})

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}
function point(got,want) {
  want.forEach((v,j) => near(got[j],v,1e-17))
}
function check(ok) {
  if (!ok) throw new Error('Unexpected voxel heat status')
}

// Weak absorption in vacuum approaches I times the Beer intensity coefficient.
const weak = run({device:{...device,cells:[{ijk:[0,0,0],n:[1,1e-7]}]}})
const density = 1e6*4*Math.PI*1e-7/532e-9
near(weak.volume.density_W_m3[0]/density,1,1e-8)
near(weak.volume.total_W/(density*(20e-9)**3),1,1e-8)
check(weak.heat===null && weak.status==='volume_only')

const projected = run({sheet_z_m:0})
const {volume,heat,projection} = projected
near(volume.total_W,3.87721563433667e-12,1e-23)
near(volume.cell_volume_m3,8e-24,1e-36)
near(projected.balance_error_W,0,1e-23)
near(projected.mapping_error_W,0,1e-23)
near(projected.density_error_W,0,1e-23)
near(volume.centroid_m[2],20e-9*volume.power_W[1]/volume.total_W,1e-21)
near(heat.power_W.length,1,0)
near(heat.power_W[0],volume.total_W,1e-23)
near(projection.max_projection_m,20e-9,1e-21)
near(projection.centroid_shift_m[2],-volume.centroid_m[2],1e-21)
check(heat.frame==='bench' && heat.source===input.source && projected.status==='projected')
check(JSON.stringify(projection.source_indices)==='[[0,1]]')
point(heat.cell_edges_m[0],[20e-9,0,0])
point(heat.cell_edges_m[1],[0,20e-9,0])

// Rotated axes, nonzero optical and bench origins, and an unheated column.
const rotated = run({device:{...device,origin_nm:[1,2,3],
  cells:[...device.cells,{ijk:[-1,0,0],n:1}]},
  origin_m:[0.001,-0.002,0.003],axes_bench:[[0,1,0],[0,0,1],[1,0,0]],sheet_z_m:6e-9})
point(rotated.volume.points_m[1],[0.001+23e-9,-0.002+1e-9,0.003+2e-9])
point(rotated.heat.points_m[1],[0.001+6e-9,-0.002-19e-9,0.003+2e-9])
near(rotated.heat.power_W[1],0,0)
near(rotated.heat.total_W,volume.total_W,1e-23)
near(run({irradiance_W_m2:2e6}).volume.total_W,2*volume.total_W,1e-23)
check(run({irradiance_W_m2:0}).volume.centroid_m===null)

const coarse = run({sheet_z_m:0,device:{...device,polar_nodes:2,azimuth_nodes:3}})
check(coarse.status==='optical_balance_unresolved' && coarse.heat===null)
near(coarse.volume.total_W,volume.total_W,1e-23)
for (const bad of [{source:''},{irradiance_W_m2:-1},{sheet_z_m:NaN},
  {axes_bench:[[1,0,0],[0,1,0],[0,0,-1]]}]) {
  let rejected = false
  try { run(bad) } catch (e) { rejected = e instanceof RangeError }
  check(rejected)
}

const iterative = changes => run({sheet_z_m:0,device:{...device,task:'voxeliter',...changes}})
const fast = iterative({})
check(fast.status==='projected' && fast.optical.status==='converged')
near(fast.heat.total_W,volume.total_W,1e-21)
point(fast.volume.centroid_m,volume.centroid_m)
fast.volume.power_W.forEach((v,i)=>near(v,volume.power_W[i],1e-21))
for (const [changes,reason] of [[{max_cells:1},'over_budget'],[{max_iterations:0},'iteration_limit']]) {
  const result = iterative(changes)
  check(result.status==='optical_unresolved' && result.optical.status===reason)
  check(result.heat===null && result.volume===null && result.projection===null)
}
const angular = iterative({polar_nodes:2,azimuth_nodes:3})
check(angular.status==='optical_balance_unresolved' && angular.heat===null)
check(angular.optical.status==='power_unresolved')

{
  const device={"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"n":[1.8,0.02]},{"ijk":[1,0,0],"n":[1.8,0.02]}]}
  const v=run({device,axes_bench:[[0,1,0],[-1,0,0],[0,0,1]],sheet_z_m:0})
  near(v.volume.total_W,57.18160547e-12,1e-19)
  near(v.volume.centroid_m[1],20e-9,1e-20)
  near(v.heat.total_W,v.volume.total_W,1e-23)
  const fail=run({device:{...device,rtol:1e-12},sheet_z_m:0})
  if(fail.volume||fail.heat||fail.status!=="optical_unresolved")throw Error("unresolved Galerkin heat")
}

{
  const q={"device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"origin_nm":[20,20,20],"cells":[{"ijk":[0,0,0],"n":[1.8,0.07]},{"ijk":[0,0,1],"n":[1.8,0.07]}],"refine_ijk":[[0,0,1]]},"source":"synthetic","irradiance_W_m2":10000000,"origin_m":[0,0,0],"axes_bench":[[1,0,0],[0,1,0],[0,0,1]]}
  const parents=voxelheat(q).volume
  const r=voxelheat({...q,octant_heat:true,sheet_z_m:4e-8})
  const children=require('../os_photonics/cubewave.cjs')(q.device).moments[1].children
  near(r.volume.total_W,parents.total_W,1e-20)
  near(r.heat.power_W.length,4,0)
  near(r.volume.power_W.length,16,0)
  children.forEach(({octant,absorption_nm2,center_nm},i)=>{
    near(r.volume.power_W[8+i],absorption_nm2*1e-11,1e-22)
    near(r.volume.power_W[i],parents.power_W[0]/8,1e-22)
    for(let j=0;j<3;j++){
      near(r.volume.ijk[8+i][j],octant[j]+(j===2?2:0),0)
      near(r.volume.points_m[8+i][j],center_nm[j]*1e-9,1e-21)
    }
  })
  near(r.projection.depth.signed_W_m,r.volume.total_W*(r.volume.centroid_m[2]-4e-8),1e-29)
  let rejected=false
  try{run({octant_heat:true})}catch{rejected=true}
  if(!rejected)throw Error("Unrefined source")
}

{
  const cube=require("../os_photonics/cubewave.cjs")
  const q={"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"origin_nm":[20,20,20],"cells":[{"ijk":[0,0,0],"n_octants":[[1.8,0.05],[1.8,0.060000000000000005],[1.8,0.07],[1.8,0.08],[1.8,0.09],[1.8,0.1],[1.8,0.11],[1.8,0.12000000000000001]]}],"refine_ijk":[[0,0,0]]}
  const a=cube(q)
  const cells=q.cells[0].n_octants.map((n,i)=>({ijk:[i>>2,(i>>1)&1,i&1],n}))
  const b=cube({...q,refine_ijk:[],pitch_nm:20,origin_nm:[10,10,10],cells})
  near(a.absorption_nm2,b.absorption_nm2,1e-10)
  near(a.scattering_nm2,b.scattering_nm2,1e-10)
  a.moments[0].children.forEach((v,i)=>near(v.absorption_nm2,b.moments[i].absorption_nm2,1e-10))
  let rejected=false
  try{cube({...q,cells:[{...q.cells[0],n:1.5}]})}catch{rejected=true}
  if(!rejected)throw Error("Ambiguous parent and child indices")
}

// A contact patch emits sites in patch coordinates, including the
// positive z depth, even though the substrate solve reverses y and z.
{
  const patch={task:'array_patch',source:'synthetic',wavelength_nm:532,pixel_nm:30,
    periods:[2,1],layers:[{indices:[[[1.4,.04]]]},{indices:[[[1.5,.02]]]}],
    missing:[[0,0,1]],irradiance_W_m2:1000,support:{n:1.5,gap_nm:0,feedback_rtol:1e-11}}
  const optical={device:patch,source:'synthetic',origin_m:[0,0,0],
    axes_bench:[[0,1,0],[-1,0,0],[0,0,1]]}
  const r=voxelheat({...optical,sheet_z_m:60e-9})
  const direct=require('../os_photonics/array_patch.cjs')({...patch,operation:'finite'}).finite
  check(r.status==='projected' && r.heat.points_m.length===2 && r.volume.points_m.length===3)
  check(r.work_W===direct.work_W && !('extinction_W' in r))
  point(r.heat.points_m[0],[0,-15e-9,60e-9])
  point(r.heat.points_m[1],[0,15e-9,60e-9])
  point(r.volume.points_m[2],[0,15e-9,45e-9])
  near(r.heat.total_W,direct.absorption_W,1e-27)
  near(r.heat.power_W[0],direct.tiles[0].absorption_W,1e-27)
  near(r.heat.power_W[1],direct.tiles[1].absorption_W,1e-27)
  const local=require('../os_photonics/subvoxel.cjs')({
    ...require('../os_photonics/array_patch.cjs')({...patch,operation:'build'}).finite_model,
    heat:{source:'synthetic',irradiance_W_m2:1000}}).heat
  near(local.power_W,r.heat.total_W,1e-27)
  local.cells.forEach((c,i)=>near(c.power_W,r.volume.power_W[i],1e-27))
  const grid={frame:'bench',origin_m:[-20e-9,-40e-9,-10e-9],shape:[2,4,4],spacing_m:Array(3).fill(20e-9)}
  const transfer=require('../os_photonics/volumegrid.cjs')({optical,grid})
  check(transfer.status==='mapped')
  near(transfer.mapped_W,r.heat.total_W,1e-27)
  const clipped=require('../os_photonics/volumegrid.cjs')({optical,grid:{...grid,shape:[2,2,4]}})
  check(clipped.status==='incomplete' && !clipped.grid)
  near(clipped.unmapped_W,r.heat.power_W[1],1e-27)
  check(voxelheat({...optical,sheet_z_m:0,balance_rtol:0}).heat===null)
  const local_conversion={source:'synthetic conversion',layer_fractions:[.5,1],
    overrides:[{at:[1,0,0],value:0}]}
  const split=voxelheat({...optical,local_conversion,sheet_z_m:60e-9})
  near(split.heat.power_W[0],direct.tiles[0].absorption_W/2,1e-27)
  near(split.heat.power_W[1],direct.layer_W[1],1e-27)
  near(split.heat.total_W+split.conversion.total_other_W,direct.absorption_W,1e-27)
  const remap=require('../os_photonics/volumegrid.cjs')({optical:{...optical,local_conversion},grid})
  near(remap.mapped_W,split.heat.total_W,1e-27)
  near(remap.conversion.total_other_W,split.conversion.total_other_W,1e-27)
  for(const bad of [{layer_fractions:[1]}, {layer_fractions:[1,1.1]},
    {overrides:[{at:[0,0,1],value:.4}]},{overrides:Array(2).fill({at:[1,0,0],value:0})}])
    require("node:assert/strict").throws(()=>voxelheat({...optical,local_conversion:{...local_conversion,...bad}}))
  for(const extra of [{},{iterative:{}}]) {
    const d={...patch,...extra,support:undefined}
    const out=voxelheat({...optical,device:d})
    check(out.status==='volume_only' && Number.isFinite(out.extinction_W))
  }
}
