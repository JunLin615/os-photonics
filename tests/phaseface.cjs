"use strict"
const solve=require("../os_photonics/phaseface.cjs")
const q=require("../os_photonics/examples.cjs").phaseface
function near(a,b){if(!(Math.abs(a-b)<2e-12))throw Error(a+" != "+b)}
const {vertices,triangles}=q.receiver_uv
// Separable full pupil. Exercise exact cancellation, near coincidence,
// the small-phase switch and multiple wraps in both coordinates.
const sinc=x=>x?Math.sin(Math.PI*x)/(Math.PI*x):1
for(const f of [0,.00000001,.039,.041,.7,1,3,53.7])for(const g of [0,-1,.2]){
  const opd_nm=vertices.map(([u,v])=>633*(f*u+g*v+.125))
  for(const {order:[m,n],amplitude:[re,im]} of solve({...q,opd_nm}).modes){
    const p=Math.PI*(f-m+g-n+.25),a=sinc(f-m)*sinc(g-n)
    near(re,a*Math.cos(p));near(im,a*Math.sin(p))
  }
}
const flat=vertices.map(()=>0)
const partial=solve({...q,opd_nm:flat,receiver_uv:{vertices,triangles:triangles.slice(0,3)}})
near(partial.modes[0].power,.64)
near(partial.modes[0].full_power_interval[0],.36)
near(partial.modes[0].full_power_interval[1],1)
for(const arg of [{orders:[[0,0],[0,0]]},{opd_nm:[0]}, {orders:[[.1,2]]}]){
  let rejected=false
  try{solve({...q,...arg})}catch{rejected=true}
  if(!rejected)throw Error("invalid input")
}
