"use strict"
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]
const mag=a=>Math.hypot(...a)
function validate(pair){
  const {source,offset_nm,fraction,mu,radius=0}=pair
  if(typeof source!=="string"||!source.trim()||!Number.isFinite(offset_nm)||
    !(Number.isFinite(fraction)&&fraction>0&&fraction<1)||
    !Array.isArray(mu)||mu.length!==2||!mu.every(Number.isFinite)||
    !(Number.isFinite(radius)&&radius>=0&&mag(mu)+radius<=1))
    throw Error("Supply sourced offset, second power share and physical coherence disk")
}
function ratio(input,power,r){
  // Solve for the two tangent levels of (P+b.x)/(I+a.x) on |x|<=r.
  // Shift the unknown by the nominal level to avoid subtracting large roots.
  const nominal=power.value/input.value
  const a=input.linear,b=power.linear.map((v,i)=>v-nominal*a[i])
  const D=input.value**2-r*r*dot(a,a)
  const center=-r*r*dot(a,b)/D
  const half=Math.hypot(center,r*mag(b)/Math.sqrt(D))
  return {nominal,range:[nominal+center-half,nominal+center+half]}
}
function combine(pair,dk,rows,norm,flux){
  const {fraction:p,offset_nm,mu,radius=0}=pair
  const n=rows.length
  // Unit phase probes for the two coherent quadratures. The cross term
  // is linear in Re(mu), Im(mu) before division by incident power.
  const factors=rows.map((_,i)=>{
    const a=-(i-(n-1)/2)*dk*offset_nm
    return [Math.sqrt(p)*Math.cos(a),Math.sqrt(p)*Math.sin(a)]
  })
  function probe(x,y){
    let incident=0
    const output=rows.map(([u,v,z],i)=>{
      const [a,b]=factors[i],re=Math.sqrt(1-p)+x*a-y*b,im=x*b+y*a
      incident+=(re*re+im*im)*rows[i][3]
      return [u*re-v*im,u*im+v*re,z]
    })
    return [incident/norm,flux(output,norm).sum]
  }
  const plus=probe(1,0),minus=probe(-1,0),quad=probe(0,1)
  const [incident,passed]=[0,1].map(i=>{
    const base=(plus[i]+minus[i])/2
    const linear=[(plus[i]-minus[i])/2,quad[i]-base]
    return {base,linear,value:base+dot(linear,mu)}
  })
  const minimum=incident.value-radius*mag(incident.linear)
  const result={incident,passed,minimum}
  if(!(minimum>1e-10))return {...result,status:"unresolved",reason:"incident_cancellation"}
  const transmission=ratio(incident,passed,radius)
  if(!transmission.range.every(Number.isFinite))throw Error("Unresolved paired receiver")
  return {...result,status:"computed",transmission}
}
module.exports={validate,combine}
