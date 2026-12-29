'use strict'
const solve=require('../os_photonics/voxeliter.cjs')
function check(ok) {if(!ok) throw Error('padded convolution mismatch')}
function compare(points) {
  const cells=points.map((ijk,i)=>({ijk,n:[1.1+.1*(i%4),.02]}))
  const request={cells,wavelength_nm:532,pitch_nm:24,polar_nodes:6,azimuth_nodes:12,
    direction:[.6,0,.8],polarization:[.8,[0,1],-.6],fields:true}
  const a=solve(request), b=solve({...request,interaction:'fft'})
  check(a.status==='converged'&&b.status==='converged')
  for (const key of ['scattering_nm2','absorption_nm2','extinction_nm2'])
    check(Math.abs(a[key]-b[key])<1e-9)
  function close(u,v) {
    check(u.flat().every((x,i)=>Math.abs(x-v.flat()[i])<1e-10))
  }
  a.moments.forEach((m,i)=>close(m.exciting,b.moments[i].exciting))
  a.far_field.forEach((f,i)=>close(f.F_nm,b.far_field[i].F_nm))
}
compare([[2,-5,3]])
compare([[0,0,0],[1,0,0],[7,0,0]])
compare([[0,1,0],[-3,2,0],[1,-1,0]])
const points=[]
for(let x=-2;x<=2;x++) for(let y=3;y<=6;y++) for(let z=0;z<3;z++)
  if((x-y+z)%3) points.push([x,y,z])
compare(points)
const sparse=solve({wavelength_nm:532,pitch_nm:10,interaction:'fft',
  cells:[{ijk:[0,0,0],n:2},{ijk:[2000000,1,0],n:2}]})
check(sparse.status==='over_budget'&&sparse.matvecs===0)
