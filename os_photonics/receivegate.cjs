"use strict"
// Rectangular exposure along a prescribed straight receive-focus trajectory.
module.exports=function integrate(spec,terms,P,scan){
  const {times_s,window_s,clock,source,interpolation}=spec??{}
  const interval=a=>Array.isArray(a)&&a.length===2&&a.every(Number.isFinite)&&
    a[0]<a[1]&&Number.isFinite(a[1]-a[0])
  if(!interval(times_s)||!interval(window_s)||![clock,source].every(x=>typeof x==="string"&&x.trim())||
    !Object.keys(spec).every(k=>["times_s","window_s","clock","source","interpolation"].includes(k)))
    throw Error("Supply a synchronized rectangular exposure and motion source")
  if(interpolation!=="linear")return {status:"unknown_motion"}
  const [start,end]=times_s,[a,b]=window_s
  if(a<start||b>end)return {status:"incomplete_coverage"}
  if(terms.length>1536)return {status:"over_budget"}
  const h=(b-a)/(end-start),mid=(a-start)/(end-start)-(end-b)/(end-start)
  const sinc=x=>x===0?1:Math.sin(x)/x
  let real=0,imag=0,sum=0,correction=0,scale=0
  const rotated=[]
  for(const [x,y,f] of terms){
    const c=Math.cos(mid*f),s=Math.sin(mid*f),u=c*x-s*y,v=s*x+c*y
    real+=u*sinc(h*f)
    imag+=v*sinc(h*f)
    scale+=Math.hypot(u,v)
    let row=u*u+v*v
    for(const [p,q,g] of rotated)row+=2*(p*u+q*v)*sinc(h*(f-g))
    const step=row-correction,next=sum+step
    correction=(next-sum)-step
    sum=next
    rotated.push([u,v,f])
  }
  const coherent=real*real+imag*imag
  if(sum<coherent-1e-12*scale**2||!Number.isFinite(sum*P*(b-a))||!Number.isFinite(sum*P))
    return {status:"unresolved"}
  const mean_W=P*Math.max(sum,coherent)
  const result={...spec,status:"integrated_grid",mean_amplitude:[real,imag],
    coherent_W:P*coherent,mean_W,energy_J:mean_W*(b-a)}
  if(scan.coupled.status==="bounded_dipoles"){
    const d=scan.coupled.amplitude_error,r=Math.sqrt(mean_W/P)
    result.coupled_W=[P*Math.max(0,r-d)**2,P*(r+d)**2]
  }
  return result
}
