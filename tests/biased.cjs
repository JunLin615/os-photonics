"use strict"
const solve=require("../os_photonics/oblique.cjs")
const film=require("../os_photonics/film.cjs")
const heat=require("../os_photonics/crystalheat.cjs")
const table=require("../os_photonics/jonestable.cjs")
const q={"wavelength_nm":600,"substrate_n":1,"layers":[{"bias_axis":[0,0,1],"n_plus":[1.6,0.01],"n_minus":[1.5,0.04],"n_parallel":1.55,"thickness_nm":425}],"excitation":{"source":"synthetic","fields":true,"intervals":64,"jones":[[0.7071067811865476,0],[0,0.7071067811865476]]}}
const layer=q.layers[0]
function near(x,y,tol=1e-10){
  if(Array.isArray(y))y.forEach((v,i)=>near(x[i],v,tol))
  else if(!(Math.abs(x-y)<tol))throw Error("bias "+x+" vs "+y)
}
const seed=require("../os_photonics/examples.cjs").crystalheat
for(const sign of [1,-1]){
  const n=sign===1?layer.n_plus:layer.n_minus
  const ref=film({wavelength_nm:600,substrate_n:1,polarization:"s",layers:[{n,thickness_nm:425}]})
  const jones=[[Math.SQRT1_2,0],[0,sign*Math.SQRT1_2]]
  const r=solve({...q,excitation:{...q.excitation,jones}})
  near(r.profile.A,ref.A)
  for(const key of ["t","r"]){
    const [[x,y],[s,t]]=r[key][0]
    near([x-sign*t,y+sign*s],ref[key])
  }
  const out=heat({...seed,intervals:64,wavelength_nm:600,stack:{layers:q.layers,substrate_n:1},
    orders:[{m:0,normal_W_m2:1e8,jones}]})
  near(out.layers[0].volume_A,ref.A,1e-6)
}
const rev=solve({...q,layers:[{...layer,bias_axis:[0,0,-1]}]})
near(rev.t[0][1],solve(q).t[1][0])
const axial={...layer,bias_axis:[1,2,-3],n_minus:layer.n_plus}
const linear={axis:axial.bias_axis,n_o:layer.n_plus,n_e:layer.n_parallel,thickness_nm:425}
const run=l=>solve({...q,angle_deg:41,layers:[l]})
near(run(axial).t,run(linear).t)
const tilted=run({...layer,bias_axis:[1,2,-3]})
near(tilted.profile.layers[0].integrated,tilted.profile.A,2e-6)
const t=table({source:"synthetic",device:{task:"oblique",layers:q.layers,substrate_n:1},
  wavelengths_nm:[600,601],angles_deg:[0,1]})
near(t.nodes[0][0].t,solve(q).t)
