'use strict'
const solve=require('../os_photonics/volumegrid.cjs')
const check=x=>{if(!x)throw Error('Unexpected sphere feedback')}
const q={"optical":{"device":{"task":"voxeliter","wavelength_nm":532,"sphere":{"radius_nm":60,"n":[1.5,0.01],"diameter_cells":3}},"source":"synthetic","focus":{"power_W":0.001,"na":0.8,"basis":"radial"},"origin_m":[0,0,0],"axes_bench":[[1,0,0],[0,1,0],[0,0,1]]},"grid":{"frame":"bench","spacing_m":[3e-8,3e-8,3e-8],"origin_m":[-6e-8,-6e-8,-6e-8],"shape":[4,4,4]},"weights":true}
const sphere=q.optical.device.sphere
const cold=solve(q)
sphere.site_indices=cold.source_ijk.map(ijk=>({ijk,n:sphere.n})).reverse()
const same=solve(q)
check(same.total_W===cold.total_W)
for(const row of sphere.site_indices)row.n=[1.5,.01+.001*row.ijk[0]]
const warm=solve(q)
check(warm.total_W>cold.total_W&&warm.centroid_m[0]>1e-10)
sphere.site_indices[0]=sphere.site_indices[1]
let rejected=false
try{solve(q)}catch(e){rejected=/duplicate sphere/.test(e.message)}
check(rejected)
