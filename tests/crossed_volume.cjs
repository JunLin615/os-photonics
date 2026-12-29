'use strict'
const solve=require('../os_photonics/crossed.cjs')
const q={"task":"crossed","wavelength_nm":600,"period_nm":500,"period_y_nm":435,"angle_deg":19,"azimuth_deg":31,"thickness_nm":80,"harmonics":1,"indices":[[1,[2.4,0.1],1],[1,[2.4,0.1],[2.4,0.1]],[1,1,1]],"nearfield":{"source":"synthetic","incident_W_m2":100000000,"subpixels":4,"volume":{"origin_m":[0,0,0],"atol":0.01}}}
const check=x=>{if(!x)throw Error('Periodic map mismatch')}
const r=solve(q).nearfield
const {grid,total_W}=r.heat
const [X,Y,Z]=grid.shape
const [x,y,z]=grid.spacing_m
check(X===12&&Y===12&&Z===4)
const pixels=r.pixel_W.map(row=>row.map(()=>0))
grid.generation_W_m3.forEach((v,k)=>{
  pixels[Math.floor((Math.floor(k/X)%Y)/4)][Math.floor(k%X/4)]+=v*x*y*z
})
pixels.forEach((row,j)=>row.forEach((v,i)=>check(Math.abs(v-r.pixel_W[j][i])<1e-12*total_W)))
q.nearfield.volume.atol=.002
check(solve(q).nearfield.heat.grid===null)
