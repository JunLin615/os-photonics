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

// On unit intervals with integral bounds, cumulative potentials have
// integer vertices (difference constraints). Enumerate the 32 bit masks.
for(let k=1;k<=15;k++){
  const bits=Array.from({length:32},(_,m)=>Array.from({length:5},(_,i)=>(m>>i)&1))
  const sum=(v,i,j)=>v.slice(i,j).reduce((a,b)=>a+b,0)
  const spans=[[0,3],[1,5],[2,4]]
  const readings=spans.map(([a,b],i)=>({id:String(i),range_nm:[500+a,500+b],
    T:sum(bits[k],a,b)/(b-a),abs_error_T:0}))
  const bins=[...Array.from({length:5},(_,i)=>({range_nm:[500+i,501+i],power_W:1+(k+3*i)%7})),
    {range_nm:[501,504],power_W:3}]
  const weights=bins.slice(0,5).map((r,i)=>r.power_W+(i>0&&i<4?1:0))
  const possible=bits.filter(m=>spans.every(([a,b])=>sum(m,a,b)===sum(bits[k],a,b)))
    .map(m=>m.reduce((s,b,i)=>s+b*weights[i],0))
  const report=solve({...q,readings,target_nm:[500,505],illumination:{source:"test",bins}})
  const {low,high,transmitted_W}=report.mixture
  check(Math.abs(transmitted_W[0]-Math.min(...possible))<1e-9)
  check(Math.abs(transmitted_W[1]-Math.max(...possible))<1e-9)
  for(const endpoint of [low,high]){
    check(Math.abs(endpoint.bound_W-endpoint.witness_W)<1e-9)
    check(endpoint.segment_T.every(x=>x>=-1e-10&&x<=1+1e-10))
    check(spans.every(([a,b])=>Math.abs(sum(endpoint.segment_T,a,b)-sum(bits[k],a,b))<1e-10))
  }
}

for(const steps of [8,16,32]){
  const {registration:exact,mixture}=solve({...pair,illumination:{source:"test",
    offset_steps:steps,bins:[{range_nm:pair.target_nm,power_W:1}]}})
  const r=mixture.registration
  for(let j=0;j<2;j++){
    check((r.transmitted_W[j]-exact.mean_T[j])*(2*j-1)>=-1e-10)
    check(Math.abs(r.transmitted_W[j]-exact.mean_T[j])<=r.pad_W+1e-10)
  }
}
// 0.25 is an interior peak. A two-step scan alone misses it.
const missed=solve({...pair,illumination:{source:"test",offset_steps:2,
  bins:[{range_nm:pair.target_nm,power_W:1}]}}).mixture.registration
check(missed.high_W<.9&&missed.transmitted_W[1]===1)
