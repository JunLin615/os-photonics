"use strict"
// Transparent propagating layers only. Return null for the full solver
// on cutoff, evanescence, coherent rear feedback or poor conditioning.
module.exports=function prepare(stack,angle,pol) {
  const plate=stack.substrate_thickness_nm!==undefined
  if((plate&&stack.coherence!==0)||stack.critical_exit!==undefined)return null
  const layers=stack.layers??[],back=stack.back_layers??[]
  const d=[...layers,...(plate?[null,...back]:[])].map(l=>l===null?0:l.thickness_nm)
  if(!d.every(v=>Number.isFinite(v)&&v>=0))return null
  const q=new Float64Array(d.length+2),y=q.slice()
  const sine=Math.sin(angle*Math.PI/180)
  function face(first,last,w) {
    let x=0,z=0,T=1
    for(let j=last-1;j>=first;j--){
      const a=y[j],b=y[j+1],r=(a-b)/(a+b)
      const phase=j===last-1?0:4*Math.PI*d[j]*q[j+1]/w
      if(phase>1e5)return null
      const c=Math.cos(phase),s=Math.sin(phase)
      const u=c*x-s*z,v=c*z+s*x
      const f=1+r*u,g=r*v,den=f*f+g*g
      if(!(den>1e-12))return null
      T*=4*a*b/((a+b)*(a+b)*den)
      x=((r+u)*f+v*g)/den
      z=(v*f-(r+u)*g)/den
    }
    const R=x*x+z*z
    return Math.abs(1-R-T)<1e-10?{R,T,balance_error:1-R-T}:null
  }
  return (indices,w)=>{
    const s=indices[0]*sine
    for(let j=0;j<indices.length;j++){
      const square=indices[j]**2
      const v=square-s*s
      if(!(v>1e-10*Math.max(1,square)))return null
      q[j]=Math.sqrt(v)
      y[j]=pol==='s'?q[j]:square/q[j]
    }
    const end=layers.length+1
    const F=face(0,end,w)
    if(!plate||!F)return F
    const B=face(end,indices.length-1,w)
    if(!B)return null
    const den=1-F.R*B.R
    if(!(den>1e-6))return null
    // Equal reflectance from both sides by lossless reciprocity.
    const T=F.T*B.T/den,R=F.R+F.T*F.T*B.R/den
    return Math.abs(1-R-T)<1e-10?{R,T,balance_error:1-R-T}:null
  }
}
