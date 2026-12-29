"use strict"
const ports=require("../os_photonics/crystalports.cjs")
const film=require("../os_photonics/filmports.cjs")
const q=require("../os_photonics/examples.cjs").crystalports
function near(a,b){
  if(Array.isArray(b))b.forEach((x,i)=>near(a[i],x))
  else if(!(Math.abs(a-b)<1e-9))throw Error("crystal port mismatch")
}
const out=ports(q)
const layer=q.layers[0]
const [[x,y],[u,v]]=out.return_port.S[0]
// Quarter-wave air gap terminated by PEC presents zero admittance.
// The input reflection is (cos delta + i n sin delta)/(cos delta - i n sin delta).
for(const sign of [1,-1]){
  const n=sign===1?layer.n_plus:layer.n_minus
  const delta=2*Math.PI*n*layer.thickness_nm/q.wavelength_nm
  const a=Math.cos(delta),b=n*Math.sin(delta)
  near([x-sign*v,y+sign*u],[(a*a-b*b)/(a*a+b*b),2*a*b/(a*a+b*b)])
}
near(out.return_port.component_deficits_W_m,[0,0])
const common={...q,substrate_n:1.52,angle_deg:35}
const n=[1.8,.1]
const iso=ports({...common,layers:[{axis:[1,1,1],n_o:n,n_e:n,thickness_nm:100}]})
for(const [k,polarization] of ["p","s"].entries()){
  const ref=film({...common,polarization,layers:[{n,thickness_nm:100}]})
  for(let i=0;i<2;i++)for(let j=0;j<2;j++)near(iso.S[2*i+k][2*j+k],ref.S[i][j])
}
const tilted=ports({...common,layers:[{...layer,bias_axis:[2,1,3],n_plus:n},
  {axis:[-1,2,1],n_o:1.6,n_e:1.3,thickness_nm:170}]})
near(tilted.onsager_error,0)
if(!(tilted.passive&&tilted.fixed_k_asymmetry>.01))throw Error("bias check")
const noBias=ports({...common,layers:[{axis:[1,2,3],n_o:1.6,n_e:1.3,thickness_nm:170}]})
near(noBias.onsager_error,0)
if(!(noBias.fixed_k_asymmetry>.01))throw Error("tilted reciprocal control")
