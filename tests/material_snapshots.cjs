"use strict"
const {indexAt,prepareStack}=require("../os_photonics/materials.cjs")
const solve=require("../os_photonics/bandbound.cjs")
const check=x=>{if(!x)throw Error("material snapshot")}
const samples=Array.from({length:129},(_,i)=>[500+i,1.5+i/128,i/256])
const layer={thickness_nm:50,n:{source:"synthetic",samples}}
const stack={layers:[layer],substrate_n:1.5}
const copy=prepareStack(stack).layers[0].n
for(let i=0;i<=1024;i++){
  const [n,k]=indexAt(copy,500+i/8)
  check(n===1.5+i/1024&&k===i/2048)
}
const q={stack,method:"taylor",polarization:"p",range_nm:[500,502],tolerance:.001}
const a=solve(q).mean_T
samples[0][1]=2.4
check(indexAt(copy,500)[0]===1.5&&indexAt(layer.n,500)[0]===2.4)
check(solve(q).mean_T[0]!==a[0])
// Invalid remote knots reject the next run even when outside the band.
samples[118][2]=-.01
let failed=false
try{solve(q)}catch{failed=true}
check(failed)
