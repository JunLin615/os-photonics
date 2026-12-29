'use strict'
const solve=require("../os_photonics/pupilheat.cjs")
const q={"task":"pupilheat","source":"synthetic","origin_m":[2e-7,2e-7,0],"axes_bench":[[1,0,0],[0,1,0],[0,0,1]],"device":{"wavelength_nm":500,"dx_nm":400,"dy_nm":400,"ex":[[[1,0],[0,0],[-1,0],[0,0]],[[0,0],[1,0],[0,0],[-1,0]],[[-1,0],[0,0],[1,0],[0,0]],[[0,0],[-1,0],[0,0],[1,0]]],"ey":[[[1,0],[0,0],[-1,0],[0,0]],[[0,0],[1,0],[0,0],[-1,0]],[[-1,0],[0,0],[1,0],[0,0]],[[0,0],[-1,0],[0,0],[1,0]]],"substrate_n":1.5,"layers":[{"n":[2,0.3],"thickness_nm":80}]},"diagonal":"02"}
function near(a,b){if(!(Math.abs(a-b)<1e-11))throw Error(a+" != "+b)}
// Two TE orders (+1,-1) and (-1,+1) share their entire depth profile.
// Their normalized absorbed intensity is 1+cos(4 pi (u-v)).
for(const diagonal of ["02","13"])for(const subdivisions of [1,3,8]){
  const r=solve({...q,diagonal,subdivisions})
  const m=diagonal==="02"?1/3+1/(8*Math.PI**2):1/3-1/(16*Math.PI**2)
  r.continuous.nodal_power_W.forEach((p,i)=>{
    near(p/r.heat.total_W,i%2===Number(diagonal==="13")?m:.5-m)
  })
}
// Relative phase tests the signed first moment and half-pixel origin.
const ramp=[1,0,-1,0].map((v,i)=>[v,[0,1,0,-1][i]])
for(const sign of [-1,1]){
  const ey=[ramp.map(([x,y])=>[1+sign*y,0])]
  const ex=[ramp.map(()=>[0,0])]
  const r=solve({...q,device:{...q.device,ex,ey},subdivisions:8})
  const {points_m,power_W,total_W}=r.heat
  const m=power_W.reduce((s,p,i)=>s+p*points_m[i][0],0)/total_W
  near(r.continuous.centroid_m[0]/1.6e-6,m/1.6e-6)
}
