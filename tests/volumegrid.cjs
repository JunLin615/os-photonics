'use strict'
const run = require('../os_photonics/volumegrid.cjs')
const {optical,grid} = require('../os_photonics/examples.cjs').volumegrid
function near(x,y,tol=1e-12) {
  if (!(Math.abs(x-y)<=tol)) throw Error(x+' versus '+y)
}
const exact = run({optical,grid})
const [p,q] = exact.grid.generation_W_m3
near(exact.shift_m[2],0,1e-22)
// Three equal bins split the two layers at one half of the middle bin.
const three = run({optical,grid:{...grid,shape:[1,1,3],spacing_m:[2e-8,2e-8,4e-8/3]}})
near(three.grid.generation_W_m3[1]/((p+q)/2),1)
near(three.mapped_W/exact.total_W,1)
const cut = run({optical,grid:{...grid,shape:[1,1,1]}})
near(cut.unmapped_W/exact.total_W,q/(p+q))
if (cut.grid!==null || cut.status!=='incomplete') throw Error('clipped grid accepted')
// The source z direction becomes bench +x, the fastest receiver axis.
const turned = run({optical:{...optical,axes_bench:[[0,1,0],[0,0,1],[1,0,0]]},
  grid:{...grid,shape:[2,2,1],spacing_m:[2e-8,1e-8,2e-8]}})
turned.grid.generation_W_m3.forEach((v,i)=>near(v/(i%2?q:p),1))
const c = Math.SQRT1_2
for (const change of [{max_cells:1},{optical:{...optical,sheet_z_m:0}},
  {optical:{...optical,axes_bench:[[c,c,0],[-c,c,0],[0,0,1]]}}]) {
  let bad=false
  try { run({optical,grid,...change}) } catch (e) { bad=e instanceof RangeError }
  if (!bad) throw Error('accepted invalid geometry or budget')
}
const failed = run({grid,optical:{...optical,device:{...optical.device,task:'voxeliter',max_iterations:0}}})
if (failed.grid!==null || failed.status!=='optical_unresolved') throw Error('failed solve passed')

const bins = run({optical,grid:{...grid,shape:[1,1,3],spacing_m:[2e-8,2e-8,4e-8/3]},weights:true})
const temperatures = [300,303,306]
const returned = bins.transfer.map(row=>row.reduce((s,[i,f])=>s+f*temperatures[i],0))
near(returned[0],301)
near(returned[1],305)
const a = returned.reduce((s,T,i)=>s+T*bins.source_power_W[i],0)
const b = bins.grid.generation_W_m3.reduce((s,d,i)=>s+d*(1.6e-23/3)*temperatures[i],0)
near(a/b,1)
