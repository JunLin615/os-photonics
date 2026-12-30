'use strict'
module.exports=function winding(at,safe,low,p0,high,sigma,k0,budget){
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
    left.push({a,b,value:l.W*dl-r.W*dr,error:margin*Math.abs(l.W-r.W),turn:dl-dr})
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
  return {status:'enclosed',visits,intervals:left.length,turns,
    interface_shift_nm:[shift-error,shift+error]}
}