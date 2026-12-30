"use strict"
const {stage,propagate}=require("./polarchain.cjs")
const {diagnose}=require("./mueller.cjs")
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i))
const zeros=()=>Array(16).fill(0)
const add=(a,b,k)=>a.forEach((_,i)=>{a[i]+=k*b[i]})
const fixed={v_convention:"p_conj_s"}
function response(J){
  const states=array(4,j=>propagate({...fixed,stokes_W:[1,+(j===1),+(j===2),+(j===3)]},J,fixed).stokes_W)
  return array(16,k=>states[k%4][k>>2]-(k%4?states[0][k>>2]:0))
}
function distance(a,b){
  return a.reduce((s,v,i)=>s+(v/a[0]-b[i]/b[0])**2,0)/3
}
function ray(device,side,{wavelength_nm,angle_deg,azimuth_deg}){
  const phi=azimuth_deg*Math.PI/180,c=Math.cos(phi),s=Math.sin(phi)
  const rotate=([x,y,z])=>[c*x+s*y,-s*x+c*y,z]
  const layers=device.layers.map(l=>{
    if(device.task==="film")return l
    if(l.oriented_lorentz){
      const o=l.oriented_lorentz
      return {...l,oriented_lorentz:{...o,terms:o.terms.map(t=>({...t,axis:rotate(t.axis)}))}}
    }
    const axis=l.bias_axis?"bias_axis":"axis"
    return l.principal_axes?{...l,principal_axes:l.principal_axes.map(rotate)}:
      {...l,[axis]:rotate(l[axis])}
  })
  const {jones}=stage({device:{...device,layers,wavelength_nm,angle_deg},side})
  const U=[[c,s],[-s,c]]
  // The receiver transports the positive-tangential radial axis back
  // to the pupil. Beam-following reflected p has the opposite sign.
  const J=array(2,i=>array(2,j=>array(2,k=>{
    let v=0
    for(let a=0;a<2;a++)for(let b=0;b<2;b++)
      v+=U[a][i]*U[b][j]*jones[a][b][k]*(a===0&&side==="R"?-1:1)
    return v
  })))
  return response(J)
}

module.exports=function pupilmix({source,device,side,rays}){
  if(!(typeof source==="string"&&source.trim()&&["film","oblique"].includes(device?.task)
    &&Object.keys(device).every(k=>["task","incident_n","substrate_n","layers"].includes(k))
    &&Array.isArray(device.layers)&&["R","T"].includes(side)&&Array.isArray(rays)
    &&rays.length&&rays.length<=4096&&rays.length*(1+device.layers.length)<=20000))
    throw Error("Supply labeled single-pass device and pupil rays")
  const groups=new Map(),total=zeros()
  let input=0
  const paths=rays.map(r=>{
    const {wavelength_nm:w,angle_deg:t,azimuth_deg:p,weight}=r
    if(![w,t,p,weight].every(Number.isFinite)||!(w>0&&t>=0&&t<90&&weight>0))
      throw Error("Invalid pupil sample")
    const M=ray({...device,source},side,r)
    if(!groups.has(w))groups.set(w,zeros())
    add(groups.get(w),M,weight)
    add(total,M,weight)
    input+=weight
    return {w,M,weight}
  })
  if(!Number.isFinite(input)||!total.every(Number.isFinite))throw Error("Weight overflow")
  const matrix=array(4,i=>total.slice(4*i,4*i+4).map(x=>x/input))
  const physics=diagnose(matrix,1e-10)
  const lines=Array.from(groups,([w,M])=>({wavelength_nm:w,gain_contribution:M[0]/input}))
  if(!(total[0]>0))return {matrix,physics,lines,status:"dark"}
  let within=0,between=0
  for(const {w,M,weight} of paths)if(M[0]>0)
    within+=weight*M[0]/total[0]*distance(M,groups.get(w))
  for(const M of groups.values())if(M[0]>0)
    between+=M[0]/total[0]*distance(M,total)
  const closure=1-physics.depolarization_index**2-within-between
  if(!Number.isFinite(closure))throw Error("Unresolved mixture")
  return {matrix,physics,lines,status:Math.abs(closure)<1e-8&&physics.status==="physical"?
    "computed":"unresolved",within_line:within,between_lines:between,closure}
}
