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
