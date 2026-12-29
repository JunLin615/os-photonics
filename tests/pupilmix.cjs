"use strict"
const solve=require("../os_photonics/pupilmix.cjs")
const fit=require("../os_photonics/physicalfit.cjs")
const examples=require("../os_photonics/examples.cjs")
const q=examples.pupilmix
function near(a,b){if(!(Math.abs(a-b)<1e-9))throw Error("pupil average")}
const a=solve(q)
const gain=.5*(5/13)**2
for(let i=0;i<4;i++)for(let j=0;j<4;j++)near(a.matrix[i][j],i===j?gain*[1,.5,.5,0][i]:0)
near(a.within_line,5/6)
near(a.between_lines,0)
near(solve({...q,rays:[q.rays[0]]}).physics.depolarization_index,1)
// Analytic powers measured with tetrahedral analyzers.
const observations=examples.physicalfit.observations.map(o=>{
  const [i,x,y]=o.incident_W,[r,u,v]=o.response
  return {...o,power_W:gain*(r*i+.5*(x*u+y*v))}
})
const inverse=fit({...examples.physicalfit,observations})
near(inverse.holdout_chi2,0)
inverse.matrix.flat().forEach((x,i)=>near(x,a.matrix.flat()[i]))
const normal=q.rays.map(r=>({...r,angle_deg:0}))
const iso=solve({...q,rays:normal})
for(let i=0;i<4;i++)near(iso.matrix[i][i],.04)
const plate={task:"oblique",substrate_n:1,layers:[{axis:[1,0,0],n_o:1,n_e:1.5,thickness_nm:600}]}
// Two exact resonant wavelengths. Half-wave at 600 nm, full-wave at 300.
const dual=solve({...q,device:plate,side:"T",rays:normal.map((r,i)=>({...r,wavelength_nm:i%2?600:300}))})
near(dual.within_line,0)
near(dual.between_lines,2/3)
near(dual.matrix[3][3],0)
near(dual.matrix[1][1],1)
