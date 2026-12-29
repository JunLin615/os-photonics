"use strict"
const solve=require("../os_photonics/bandwindows.cjs")
const q=require("../os_photonics/examples.cjs").bandwindows
const check=x=>{if(!x)throw Error("window bounds")}
for(let k=1;k<=3;k++){
  const readings=q.readings.slice(0,k)
  const result=solve({...q,readings})
  const {knots_nm:x,mean_T}=result
  check(mean_T[0]===0&&Math.abs(mean_T[1]-[1,.51005,.0301][k-1])<1e-10)
  for(const {segment_T:t} of [result.low,result.high]){
    check(t.every(v=>v>=-1e-12&&v<=1+1e-12))
    for(const row of readings){
      const [lo,hi]=row.range_nm
      const sum=t.reduce((s,v,i)=>s+v*Math.max(0,Math.min(hi,x[i+1])-Math.max(lo,x[i])),0)
      check(Math.abs(sum/(hi-lo)-row.T)<row.abs_error_T+1e-12)
    }
  }
}
const exact=q.readings.map(r=>({...r,abs_error_T:0}))
check(solve({...q,readings:exact}).mean_T.every(x=>Math.abs(x-.01)<1e-10))
check(solve({...q,target_nm:[700,701]}).mean_T[1]===1)
let rejected=false
try{solve({...q,readings:[...exact,{...exact[0],id:"conflict",T:.02}]})}
catch(e){rejected=/Inconsistent/.test(e.message)}
check(rejected)

const shifted=solve({...q,offset_radius_nm:.001}).registration
check(Math.abs(shifted.mean_T[1]-.0801)<1e-10)
// Both endpoints of the offset interval miss the actual maximum.
// Exactly 0.75 nm on the left and 0.25 nm on the right can transmit.
const pair={...q,readings:[
  {id:"left",range_nm:[500,501],T:.75,abs_error_T:0},
  {id:"right",range_nm:[501,502],T:.25,abs_error_T:0}
],target_nm:[500.5,501.5],offset_radius_nm:.4}
const {registration:b}=solve(pair)
check(Math.abs(b.high_offset_nm-.25)<1e-10&&Math.abs(b.low_offset_nm+.25)<1e-10)
check(b.mean_T[1]>1-1e-10&&b.mean_T[0]<1e-10)
for(const trial of [q,pair]){
  const radius=trial.offset_radius_nm??.013
  const band=solve({...trial,offset_radius_nm:radius}).registration
  for(const off of [...Array.from({length:32},(_,i)=>radius*(i-16)/16),band.low_offset_nm,band.high_offset_nm]){
    const {mean_T:[l,h]}=solve({...trial,offset_radius_nm:undefined,
      readings:trial.readings.map(r=>({...r,range_nm:r.range_nm.map(x=>x+off)}))})
    check(l>=band.mean_T[0]-1e-9&&h<=band.mean_T[1]+1e-9)
    if(off===band.low_offset_nm)check(Math.abs(l-band.mean_T[0])<1e-9)
    if(off===band.high_offset_nm)check(Math.abs(h-band.mean_T[1])<1e-9)
  }
}
