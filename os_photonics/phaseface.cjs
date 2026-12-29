"use strict"
const mesh=require("./triorder.cjs")
const tau=2*Math.PI
function segment(a,b){
  const d=(b-a)/2,s=d?Math.sin(d)/d:1,m=(a+b)/2
  return [s*Math.cos(m),s*Math.sin(m)]
}
// Average of exp(i phase) for affine phase on a uniform simplex.
function mean(phases){
  const [a,b,c]=phases.sort((x,y)=>x-y)
  if(c-a>.25){
    const [u,v]=segment(a,b),[x,y]=segment(b,c)
    return [2*(y-v)/(c-a),2*(u-x)/(c-a)]
  }
  // Center at the middle vertex. Complete homogeneous polynomials
  // in the other two offsets give the integrated Taylor coefficients.
  const x=a-b,y=c-b
  let prev=0,h=1,w=1,re=1,im=0
  for(let n=1;n<=14;n++){
    const next=(x+y)*h-x*y*prev
    prev=h;h=next
    w/=n+2
    const t=(n%4>=2?-1:1)*w*h
    if(n%2)im+=t
    else re+=t
  }
  return [Math.cos(b)*re-Math.sin(b)*im,Math.sin(b)*re+Math.cos(b)*im]
}
module.exports=({receiver_uv,wavelength_nm,opd_nm,orders,source})=>{
  const {vertices,area}=mesh(receiver_uv)
  if(typeof source!=="string"||!source.trim()||!Number.isFinite(wavelength_nm)||wavelength_nm<=0||
    !Array.isArray(opd_nm)||opd_nm.length!==vertices.length||
    !opd_nm.every(d=>Number.isFinite(d)&&Math.abs(d/wavelength_nm)<=1e4)||
    !Array.isArray(orders)||!orders.length||orders.length>1024||
    !orders.every(o=>Array.isArray(o)&&o.length===2&&o.every(i=>Number.isInteger(i)&&Math.abs(i)<=10000))||
    new Set(orders.map(String)).size!==orders.length)throw Error("Require sourced OPD and unique integer orders")
  const missing=Math.max(0,1-area)
  const modes=orders.map(([m,n])=>{
    let x=0,y=0
    const phases=vertices.map(([u,v],i)=>tau*(opd_nm[i]/wavelength_nm-m*u-n*v))
    for(const ids of receiver_uv.triangles){
      const [[a,b],[c,d],[e,f]]=ids.map(i=>vertices[i])
      const w=((c-a)*(f-b)-(d-b)*(e-a))/2
      const [re,im]=mean(ids.map(i=>phases[i]))
      x+=w*re;y+=w*im
    }
    const r=Math.hypot(x,y)
    return {order:[m,n],amplitude:[x,y],power:r*r,
      full_power_interval:[Math.min(1,Math.max(0,r-missing))**2,Math.min(1,r+missing)**2]}
  })
  const remaining=area-modes.reduce((s,m)=>s+m.power,0)
  if(!(remaining>=-1e-10))throw Error("Unresolved modal power balance")
  return {source,modes,covered_area:area,unselected_power:remaining}
}
