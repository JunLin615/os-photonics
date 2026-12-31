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

// Transform the order into the substrate frame, then rotate its
// propagation direction onto the nearest optical axis without twist.
module.exports.annulus=function annulus(request,orders,footprint_W,model) {
  const {aperture,projector}=require('./subvoxel.cjs')
  const {background_n:host,substrate_n:glass,polarization}=model
  const {side,na,inner_na,azimuth_deg,span_deg,analyzer}=aperture(request,host,glass,polarization)
  const top=side==='upper', project=projector(analyzer)
  let collected_W=0,selected_W=0,specular_W=0,diffracted_W=0,supercritical_W=0
  const hits=orders.filter(o=>o.side===(top?'R':'T')).map(o=>{
    const {m,n,direction:[x,y,z],p_axis:p,s_axis:s,amplitude:[P,S],fraction}=o
    const r=Math.hypot(x,y), radial_na=r*(top?host:glass)
    const phi=r?Math.atan2(-y,x)*180/Math.PI:null
    const delta=r?Math.abs(((phi-azimuth_deg+540)%360)-180):null
    const azimuth_margin_deg=r?span_deg/2-delta:null
    const margin_na=Math.min(radial_na-inner_na,na-radial_na)
    // All closed sectors share the central ray.
    const accepted=margin_na>=0 && (!r || azimuth_margin_deg>=0)
    const power_W=fraction*footprint_W
    let analyzed_W=power_W
    if (project) {
      // Rotation of transverse E into the pupil. For a unit direction
      // the stable tangential correction uses 1/(1+|z|).
      const X=[], Y=[]
      for(let j=0;j<2;j++) {
        const E=p.map((v,i)=>P[j]*v+S[j]*s[i])
        const correction=Math.sign(z)*E[2]/(1+Math.abs(z))
        X.push(E[0]-x*correction)
        Y.push(-E[1]+y*correction)
      }
      const [a,b]=project(X,Y)
      analyzed_W=(a*a+b*b)*footprint_W
    }
    if(accepted) {
      collected_W+=power_W
      selected_W+=analyzed_W
      if(!m&&!n) specular_W+=power_W
      else diffracted_W+=power_W
      if(radial_na>host) supercritical_W+=power_W
    }
    return {m,n,radial_na,azimuth_deg:phi,margin_na,azimuth_margin_deg,accepted,power_W,analyzed_W}
  })
  return {side,na,inner_na,azimuth_deg,span_deg,analyzer,hits,collected_W,selected_W,
    specular_W,diffracted_W,supercritical_W}
}
