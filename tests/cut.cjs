"use strict"
const run=require("../os_photonics/uniformity.cjs")
const beam=require("../os_photonics/cut.cjs")
const q={"source":"synthetic map","specimen":"air witness","instrument":"ideal scanner","kind":"synthetic","stack":{"layers":[{"n":2,"thickness_nm":150}],"substrate_n":1},"scale_range":[0.8,1.2],"slope_per_mm":0.001,"bins":512,"sites":[{"xy_mm":[0,0],"readings":[{"quantity":"R","angle_deg":0,"polarization":"s","wavelength_nm":600,"abs_error":0.08,"split":"fit","id":"a","value":0.08},{"quantity":"R","angle_deg":0,"polarization":"s","wavelength_nm":480,"abs_error":0.001,"split":"probe","id":"p","value":0.36}]},{"xy_mm":[10,0],"readings":[{"quantity":"R","angle_deg":0,"polarization":"s","wavelength_nm":720,"abs_error":0.001,"split":"probe","id":"s","value":0.36}]}],"beam":{"rays":[{"id":"p","power_W":0.5},{"id":"s","power_W":0.5}]}}
const check=v=>{if(!v)throw Error("beam cover")}
const result=run(q).beam
check(result.selected_W[0]>.136&&result.selected_W[1]<.185)
const loose=run({...q,slope_per_mm:.1}).beam
check(loose.selected_W.every((v,i)=>Math.abs(v-result.independent_W[i])<1e-10))
const partial=run({...q,beam:{...q.beam,uncovered_W:.2}}).beam
check(Math.abs(partial.selected_W[1]-result.selected_W[1]-.2)<1e-10)
const R=(x,w)=>{
  const f=.5625*Math.sin(2*Math.PI*300*x/w)**2
  return f/(1+f)
}
for(let k=0;k<=400;k++)for(let j=Math.max(k-10,0);j<=Math.min(400,k+10);j++){
  const p=(R(.8+k/1000,480)+R(.8+j/1000,720))/2
  check(p>=result.selected_W[0]&&p<=result.selected_W[1])
}
// Brute force 3-site nonconvex masks, all pairwise edge distances.
const at=[[0,0],[2,0],[0,3]]
for(let t=0;t<12;t++){
  const cost=(i,j)=>.4+.3*Math.cos(3*i+j*(t+1))
  const positions=at.map((xy_mm,i)=>({xy_mm,
    active:Array.from({length:6},(_,k)=>(k+i+t)%4!==0),
    rows:[{id:i,split:"probe",ranges:Array.from({length:6},(_,j)=>[cost(i,j),cost(i,j)+.1])}]}))
  const out=beam(positions,[0,1,2,3,4,5,6],.45,{rays:at.map((_,id)=>({id,power_W:1}))})
  const values=[]
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let k=0;k<6;k++){
    if(Math.abs(i-j)>1||Math.abs(i-k)>2||Math.abs(j-k)>2||
      ![i,j,k].every((v,s)=>positions[s].active[v]))continue
    values.push(cost(0,i)+cost(1,j)+cost(2,k))
  }
  check(Math.abs(out.selected_W[0]-Math.min(...values))<1e-8)
  check(Math.abs(out.selected_W[1]-Math.max(...values)-.3)<1e-8)
}
