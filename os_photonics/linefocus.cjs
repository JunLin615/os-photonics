'use strict'
const open=require('./open2d.cjs').angular
const tau=2*Math.PI
const rad=tau/360
const abs2=([x,y])=>x*x+y*y
const rot=([x,y],a)=>[x*Math.cos(a)-y*Math.sin(a),y*Math.cos(a)+x*Math.sin(a)]
const positive=v=>Number.isFinite(v)&&v>0

// Angular spectrum of a line focus. Use the same nodes for exciting
// the contrast currents and resolving the forward interference term.
module.exports=function linefocus({device,source,power_W,length_y_m,center_m,
  pupil,opposed_pupil,focus_nm=[0,0],panels=32,collection_deg=[-90,90]}) {
  const k=tau*(device.background_n??1)/device.wavelength_nm
  const [lo,hi]=collection_deg
  if (!(positive(power_W)&&positive(length_y_m)&&positive(k)&&
      device.angle_deg===undefined&&device.absorption===undefined&&
      Array.isArray(focus_nm)&&focus_nm.length===2&&focus_nm.every(Number.isFinite)&&
      Array.isArray(collection_deg)&&collection_deg.length===2&&[lo,hi].every(Number.isFinite)&&
      lo>=-90&&lo<hi&&hi<=90&&Number.isInteger(panels)&&panels>=4&&panels<=1024&&
      Array.isArray(pupil)&&pupil.length>=1&&pupil.length<=128))
    throw Error('Invalid angular focus, power, detector or device')
  const bilateral=opposed_pupil!==undefined
  if(bilateral&&(!Array.isArray(opposed_pupil)||opposed_pupil.length<1||opposed_pupil.length>128))
    throw Error('Expected 1 to 128 opposing pupil bins')
  const entries=[...pupil]
  if(bilateral)for(const {range_deg,amplitude} of opposed_pupil){
    if(!Array.isArray(range_deg)||range_deg.length!==2||
       !range_deg.every(a=>Number.isFinite(a)&&a>=-90&&a<=90))
      throw Error('Expected opposing pupil angles relative to -z')
    entries.push({range_deg:range_deg.map(a=>a+180),amplitude})
  }
  const edges=new Set([-90,90,270])
  let previous=-90,total=0,forward=0,backward=0
  for (const [i,{range_deg,amplitude}] of entries.entries()) {
    const [a,b]=range_deg
    if (!(Array.isArray(range_deg)&&range_deg.length===2&&[a,b].every(Number.isFinite)&&
        a>=previous&&a<b&&b<=(i<pupil.length?90:270)&&Array.isArray(amplitude)&&amplitude.length===2&&
        amplitude.every(Number.isFinite))) throw Error('Order non-overlapping pupil bins')
    edges.add(a)
    edges.add(b)
    const energy=abs2(amplitude)*(b-a)*rad
    if(i<pupil.length)forward+=energy
    else backward+=energy
    total=forward+backward
    previous=b
  }
  if (!positive(total)) throw Error('Require a nonzero pupil')
  const sorted=[...edges].sort((a,b)=>a-b),nodes=[]
  for(let i=1;i<sorted.length;i++) {
    const a=sorted[i-1],b=sorted[i],n=Math.ceil(panels*(b-a)/180)
    const weight=(b-a)*rad/n
    const entry=entries.find(({range_deg:[l,h]})=>l<=a && b<=h)
    for(let j=0;j<n;j++) {
      const deg=a+(b-a)*(j+.5)/n
      const sx=Math.sin(deg*rad),sz=Math.cos(deg*rad)
      const phase=-k*(sx*focus_nm[0]+sz*focus_nm[1])
      const A=entry?rot(entry.amplitude,phase).map(v=>v/Math.sqrt(total)):[0,0]
      nodes.push({deg,sx,sz,A,weight})
    }
  }
  function incident(c) {
    let x=0,y=0
    for (const {A,weight,sx,sz} of nodes) {
      const [u,v]=rot(A,sx*c.x+sz*c.z)
      x+=weight*u
      y+=weight*v
    }
    return [x,y]
  }
  function extinction(far) {
    return far.reduce((s,{F:[x,y]},i)=>{
      const {A:[a,b],weight}=nodes[i]
      return s+weight*(a*y-b*x)
    },0)
  }
  const width_nm=tau/k
  const incident_W_m2=power_W/(width_nm*1e-9*length_y_m)
  const out=open({...device,directions:nodes.length,
    absorption:{source,incident_W_m2,length_y_m,center_m}},{nodes,incident,extinction})
  if (!out.absorption) return out
  const {absorption,far_field,flux_balance_error_nm,scattering_nm,extinction_nm,
    flux_scattering_nm,absorption_nm,cell_absorption_nm,balance_error_nm,Ey,Hy,...diagnostics}=out
  const {incident_W_m2:reference_W_m2,incident_E_V_m:reference_E_V_m,
    incident_H_A_m:reference_H_A_m,cross_section_W:integrated_W,
    cross_section_error_W:integral_error_W,...heat}=absorption
  let transmitted_W=0,reflected_W=0,collected_W=0
  const spectrum=nodes.map(({deg,A:[a,b],weight},i)=>{
    const [x,y]=far_field[i].F
    const outgoing=[a-y/(2*tau),b+x/(2*tau)]
    const watts=power_W*weight*abs2(outgoing)
    if (deg<90) transmitted_W+=watts
    else reflected_W+=watts
    const half=weight/(2*rad)
    const accepted=Math.max(0,Math.min(deg+half,hi)-Math.max(deg-half,lo))
    collected_W+=watts*Math.min(1,accepted/(2*half))
    return {angle_deg:deg,weight_rad:weight,incident:[a,b],outgoing,watts}
  })
  return {...diagnostics,reference_W_m2,reference_E_V_m,reference_H_A_m,heat:{...heat,integrated_W,integral_error_W},spectrum,
    ...(bilateral?{forward_in_W:power_W*(forward/total),backward_in_W:power_W*(backward/total),
      forward_out_W:transmitted_W,backward_out_W:reflected_W}:{transmitted_W,reflected_W}),
    collected_W,scattered_W:power_W*scattering_nm/width_nm,
    extinction_W:power_W*extinction_nm/width_nm,absorbed_W:heat.total_W,
    balance_error_W:power_W-transmitted_W-reflected_W-heat.total_W,
    flux_balance_error_W:power_W*flux_balance_error_nm/width_nm}
}
