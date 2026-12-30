'use strict'
module.exports=function winding(at,safe,low,p0,high,sigma,k0,budget,offsets){
  const left=[]
  let visits=0
  function split(a,b,depth){
    if(++visits>budget)return false
    const disk=safe(a,b,true)
    if(!disk){
      const m=(a+b)/2
      if(depth>=50||m===a||m===b||!split(a,m,depth+1)||!split(m,b,depth+1))return false
      return true
    }
    const [x,y]=disk.center
    const arg=([u,v])=>Math.atan2(x*v-y*u,x*u+y*v)
    const l=at(a),r=at(b)
    const dl=arg(l.r),dr=arg(r.r)
    const margin=disk.half+1e-7
    if(Math.max(Math.abs(dl),Math.abs(dr))>margin)return false
    left.push({a,b,x,y,angle:margin,value:l.W*dl-r.W*dr,error:margin*Math.abs(l.W-r.W),turn:dl-dr})
    return true
  }
  const unresolved=()=>({status:'unresolved',visits})
  if(!split(low,p0,0)||!split(p0,high,0))return unresolved()
  // Bisect the interval contributing the largest weighted phase
  // uncertainty. Keep the two sides of the Gaussian separate.
  while(visits+2<=budget){
    let j=0
    for(let i=1;i<left.length;i++)if(left[i].error>left[j].error)j=i
    const {a,b}=left[j],m=(a+b)/2
    left[j]=left[left.length-1]
    left.pop()
    if(!(a<m&&m<b&&split(a,m,0)&&split(m,b,0)))return unresolved()
  }
  const mass=k0*sigma*Math.sqrt(2*Math.PI)*.9999999999999988
  const totals=left.reduce((r,l)=>[r[0]+l.value/mass,r[1]+l.error/mass,r[2]+l.turn/(2*Math.PI)],[0,0,0])
  const [shift,error,turns]=totals
  // For a matched power wave the overlap is the Gaussian-weighted
  // reflection with a linear translation phase. Bound its arc and
  // the local midpoint error in the Gaussian weight separately.
  const receivers=offsets.map(x_nm=>{
    let real=0,imag=0,error=0
    const arcs=[]
    for(const {a,b,x,y,angle} of left){
      const p=(a+b)/2, span=b-a
      const phase=k0*(p-p0)*x_nm
      const value=span*Math.exp(-.5*((p-p0)/sigma)**2)*k0/mass
      const u=(Math.abs(p-p0)-span/2)/sigma
      const quadrature=span**3/(24*sigma*sigma)*k0/mass*
        Math.min(1,(1+(u+span/sigma)**2)*Math.exp(-.5*u*u))
      arcs.push([value,Math.atan2(y,x)+phase,angle+k0*span*Math.abs(x_nm)/2,quadrature])
      real+=value*Math.cos(Math.atan2(y,x)+phase)
      imag+=value*Math.sin(Math.atan2(y,x)+phase)
      error+=quadrature+2*value*Math.sin(Math.min(Math.PI,angle+k0*span*Math.abs(x_nm)/2)/2)
    }
    const size=Math.hypot(real,imag)
    // Project onto the estimated phase. This is a lower bound in
    // any direction, especially useful for nearly identical modes.
    const direction=Math.atan2(imag,real)
    let projected=0
    for(const [weight,theta,half,massError] of arcs){
      const delta=theta-direction
      const distance=Math.abs(Math.atan2(Math.sin(delta),Math.cos(delta)))
      projected+=weight*Math.cos(Math.min(Math.PI,distance+half))-massError
    }
    const lower=Math.max(0,size-error,projected)**2
    // Two unit modes both collecting >= L from the same unit field
    // must have mutual overlap magnitude >= 2L-1. Removing the two
    // tails beyond 8 sigma changes the Gaussian overlap by < 3e-15.
    const target=2*lower-1-4e-15
    if(!(lower<=Math.min(1,(size+error)**2)))return {x_nm,status:'unresolved'}
    const radius=target>0?Math.sqrt(-2*Math.log(target))/(k0*sigma):null
    return {x_nm,amplitude_radius:error,estimate:[real,imag],
      competitive_nm:radius===null?null:[x_nm-radius,x_nm+radius],
      power:[lower,Math.min(1,size+error)**2]}
  })
  return {receivers,status:'enclosed',visits,intervals:left.length,turns,
    interface_shift_nm:[shift-error,shift+error]}
}