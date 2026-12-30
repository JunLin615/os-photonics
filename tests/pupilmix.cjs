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

const crystalDevice={"task":"oblique","layers":[{"thickness_nm":200,"oriented_lorentz":{"source":"synthetic two directions","epsilon_inf":2.25,"valid_nm":[500,620],"terms":[{"axis":[1,1,0],"term":[0.08,550,0.1]},{"axis":[1,-1,0],"term":[0.02,550,0.1]}]}}],"substrate_n":[3.7,0.12]}
const spec=(device,angle_deg,azimuth_deg,side="R")=>solve({device,side,source:"synthetic",
  rays:[{angle_deg,azimuth_deg,wavelength_nm:580,weight:1}]}).matrix
const m0=spec(crystalDevice,0,0)
for(const phi of [17,45,134]){
  const m=spec(crystalDevice,0,phi)
  m.forEach((row,i)=>row.forEach((v,j)=>near(v,m0[i][j])))
}
// At normal incidence the eigenvectors are the two diagonals in the lab.
// The signs of U and V are sensitive to swapping the two resonances.
near(m0[0][2],-.04397642007662356)
near(m0[1][3],.039761797732667636)
const bareExit=spec({...crystalDevice,layers:[]},56,0)
const rp=[-.35985369513950416,-.013368342208520807]
const rs=[-.7317288348656442,-.007930293090267392]
near(bareExit[0][0],(.12967339447895931+.5354899773223308)/2)
near(bareExit[2][2],rp[0]*rs[0]+rp[1]*rs[1])
near(bareExit[3][2],rp[1]*rs[0]-rp[0]*rs[1])
let refused=false
try{spec(crystalDevice,0,0,"T")}catch(e){refused=/propagating port/.test(e.message)}
if(!refused)throw Error("absorbing medium is not an external power port")
