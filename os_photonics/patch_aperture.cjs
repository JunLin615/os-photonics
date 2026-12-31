'use strict'

// Same gnomonic projection as cubereceiver. A discrete order on an
// aperture edge is included, with its signed distance retained.
module.exports=function aperture({axis,x_axis:X,distance_m:D,size_m},orders,footprint_W) {
  const Y=axis.map((_,i)=>axis[(i+1)%3]*X[(i+2)%3]-axis[(i+2)%3]*X[(i+1)%3])
  const dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0)
  let collected_W=0, specular_W=0, diffracted_W=0
  const hits=orders.map(({side,m,n,direction,fraction})=>{
    const z=dot(direction,axis)
    const power_W=fraction*footprint_W
    const order={side,m,n,power_W}
    if (z<=0) return {...order,accepted:false,xy_m:null,margin_m:null}
    const xy_m=[X,Y].map(v=>D*dot(direction,v)/z)
    if (!xy_m.every(Number.isFinite))
      return {...order,accepted:false,xy_m:null,margin_m:null}
    const margin_m=Math.min(...xy_m.map((x,i)=>size_m[i]/2-Math.abs(x)))
    const accepted=margin_m>=0
    if (accepted) {
      collected_W+=power_W
      if (m===0 && n===0) specular_W+=power_W
      else diffracted_W+=power_W
    }
    return {...order,accepted,xy_m,margin_m}
  })
  return {collected_W,specular_W,diffracted_W,hits}
}
