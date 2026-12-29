"use strict";
const solve=require("../os_photonics/crossing.cjs");
function check(ok){if(!ok)throw Error("crossing test");}
const q={"source":"synthetic timed scan","axis":"sample_K","level":0.5,"error_T":0.01,"error_K":0.02,"sync_s":0.1,"up":{"thermometry":[[0,340.15],[1,340.2],[2,340.25]],"exposures":[[0.5,0.9,0.4],[1.1,1.5,0.6]]},"down":{"thermometry":[[0,339.85],[1,339.8],[2,339.75]],"exposures":[[0.5,0.9,0.6],[1.1,1.5,0.4]]}};
let [l,h]=solve(q).width_K;
check(Math.abs(l-.26)<1e-12 && Math.abs(h-.54)<1e-12);
check(solve({...q,error_T:.11}).down.status==="threshold_uncovered");
check(solve({...q,sync_s:.6}).up.status==="time_uncovered");
for(const bad of [{axis:"K"},{source:""},{error_K:-1},{sync_s:Infinity},
  {down:{...q.down,thermometry:q.up.thermometry}},
  {down:{...q.down,exposures:q.up.exposures}},
  {up:{...q.up,exposures:[[0,1,.3],[.5,2,.7]]}}]){
  let failed=false;
  try{solve({...q,...bad});}catch(e){failed=true;}
  check(failed);
}

// Same T(x) in both directions. Camera timestamps lead the thermometer
// by four seconds. Integrate a cubic response over each rectangular gate.
function path(s,shift) {
  const thermometry=Array.from({length:161},(_,i)=>[i/8,340+s*.05*(i/8-10)]);
  const exposures=[];
  for(let i=0;i<32;i++){
    const a=6+i/4,b=a+.25;
    const F=t=>.5*t+s*(.025*(t-10)**2+.00025*(t-10)**4);
    exposures.push([a+shift,b+shift,(F(b)-F(a))/(b-a)]);
  }
  return {thermometry,exposures};
}
function observation(shift,sync_s){
  return solve({...q,up:path(1,shift),down:path(-1,shift),sync_s,error_T:.001,error_K:.002});
}
const naive=observation(4,0), honest=observation(4,4), corrected=observation(0,0);
check(naive.width_K[0]>.36 && naive.width_K[1]<.44);
check(honest.width_K[0]<0 && honest.width_K[1]>.8);
check(corrected.width_K[0]<0 && corrected.width_K[1]<.04);
module.exports=[naive.width_K,honest.width_K,corrected.width_K];
