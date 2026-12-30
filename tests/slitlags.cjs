"use strict"
const plan=require("../os_photonics/slitlags.cjs")
for(const n of [128,137,256]){
  const run=plan(n)
  for(const sign of [-1,1,0]){
    const rows=Array.from({length:n},(_,i)=>[
      sign*Math.cos(.132*i),sign*Math.sin(.23*i+.4),.5+.2*Math.cos(.07*i)])
    const [x,y]=run(rows)
    for(let d=0;d<n;d++){
      let a=0,b=0
      for(let i=d;i<n;i++){
        const [u,v,p]=rows[i],[s,t,q]=rows[i-d],weight=d?p/q+q/p:1
        a+=weight*(u*s+v*t)
        b+=weight*(v*s-u*t)
      }
      if(!(Math.hypot(a-x[d],b-y[d])<1e-11))throw Error("Slit lag mismatch")
    }
  }
}
