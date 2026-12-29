"use strict"
const solve=require("../os_photonics/slitbound.cjs")
const q=require("../os_photonics/examples.cjs").slitbound
const check=x=>{if(!x)throw Error("slit response bound")}
const tri=q.readings[0]
const box={...tri,response:{source:"uniform",rows:[[530,1],[534,1]]}}
const U=solve(q).mean_T[1],b=solve({...q,readings:[box]}).mean_T[1]
check(U>=Math.SQRT1_2&&U<Math.SQRT1_2+1e-8&&Math.abs(b-.1)<1e-8)
check(solve({...q,readings:[tri,{...tri,id:"B",T:.3}]}).status==="inconsistent")
const same=solve({...q,target:tri.response,readings:[{...tri,T:.44,abs_error_T:.01}]})
check(Math.abs(same.mean_T[0]-.43)<1e-8&&Math.abs(same.mean_T[1]-.45)<1e-8)
// Affine T: symmetric kernels read their center value exactly.
const affine=w=>.45+.13*(w-532)
for(const center of [530.2,531,532,533.5]){
  const target={source:"tent",rows:[[center-.4,0],[center,1],[center+.4,0]]}
  const readings=[{...tri,T:.45},{...box,id:"B",T:.45},
    {...tri,id:"C",T:affine(531),response:{source:"tent",rows:[[530,0],[531,4],[532,0]]}}]
  const [l,h]=solve({...q,readings,target}).mean_T
  check(l<=affine(center)&&h>=affine(center))
}
for(const rows of [[[530,0],[531,0]],[[530,-1],[532,1]],[[533,1],[532,1]]]){
  let failed=false
  try{solve({...q,target:{source:"test",rows}})}catch{failed=true}
  check(failed)
}
