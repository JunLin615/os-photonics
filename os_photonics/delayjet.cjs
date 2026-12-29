'use strict'
// Coefficients of 1, u and u^2 for u=(omega-omega0)/omega0.
const add=([a,b],[x,y])=>[a+x,b+y]
const neg=([a,b])=>[-a,-b]
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const div=([a,b],[x,y])=>[(a*x+b*y)/(x*x+y*y),(b*x-a*y)/(x*x+y*y)]
const zero=[0,0],real=x=>[[x,0],zero,zero],one=real(1)
const plus=([a,b,c],[x,y,z])=>[add(a,x),add(b,y),add(c,z)]
const minus=(p,q)=>plus(p,q.map(neg))
const product=([a,b,c],[x,y,z])=>[mul(a,x),add(mul(a,y),mul(b,x)),
  add(add(mul(a,z),mul(b,y)),mul(c,x))]
const square=x=>product(x,x)
function ratio([a,b,c],[x,y,z]){
  const p=div(a,x),q=div(add(b,neg(mul(p,y))),x)
  return [p,q,div(add(c,neg(add(mul(p,z),mul(q,y)))),x)]
}
function root([[a,b],x,y]){
  const h=Math.sqrt((Math.hypot(a,b)+Math.abs(a))/2)
  const p=a>=0?[h,b/(2*h)]:[b/(2*h),h]
  const twice=add(p,p),q=div(x,twice)
  return [p,q,div(add(y,neg(mul(q,q))),twice)]
}
function wave([[a,b],x,y]){
  const p=mul([Math.exp(-b),0],[Math.cos(a),Math.sin(a)])
  return [p,mul(p,mul([0,1],x)),mul(p,add(mul([0,1],y),mul([-.5,0],mul(x,x))))]
}
function phase([a,b,c]){
  const d=div(b,a)
  return [d[1],2*div(c,a)[1]-mul(d,d)[1]]
}

function epsilon(m,index,w,freq){
  if(m?.samples){
    const j=m.samples.findIndex(([x])=>x>=w)
    const [u,a,b]=m.samples[j-1],[v,c,d]=m.samples[j]
    const slope=[(c-a)*w/(v-u),(d-b)*w/(v-u)]
    return square([index,neg(slope),slope])
  }
  if(!m?.model)return [mul(index,index),zero,zero]
  let eps=real(m.epsilon_inf??1)
  for(const [strength,resonance,gamma] of m.terms){
    let denominator
    if(m.model==="sellmeier"){
      denominator=minus(one,product(real(resonance/(w*w)),square(freq)))
    }else{
      const x=product(real(resonance/w),freq)
      denominator=minus(minus(one,square(x)),product([[0,gamma],zero,zero],x))
    }
    eps=plus(eps,ratio(real(strength),denominator))
  }
  eps[0]=mul(index,index)
  return eps
}

module.exports=function local(input,center,omega,floor){
  const {wavelength_nm:w,incident_n=1,substrate_n,layers=[],angle_deg=0,polarization}=input
  const media=[incident_n,...layers.map(l=>l.n),substrate_n]
  const issue=media.some(m=>m?.model&&!["sellmeier","lorentz"].includes(m.model))?"unsupported_material":
    media.some(m=>m?.samples?.some(([x])=>x===w))?"material_knot":
    media.some(m=>m?.valid_nm?.includes(w))?"material_endpoint":null
  function empty(status){return {status,gd_fs:null,gdd_fs2:null}}
  if(issue)return {r:empty(issue),t:empty(issue)}
  const freq=[[1,0],[1,0],zero]
  const eps=media.map((m,i)=>epsilon(m,center.indices[i],w,freq))
  const sx2=product(eps[0],real(Math.sin(angle_deg*Math.PI/180)**2))
  const q=eps.map(x=>root(minus(x,sx2)))
  const Y=polarization==="s"?q:eps.map((x,i)=>ratio(x,q[i]))
  let r=real(0),transmitted=[0,0]
  let logSlope=0
  for(let i=layers.length;i>=0;i--){
    const bottom=plus(Y[i],Y[i+1])
    const f=ratio(minus(Y[i],Y[i+1]),bottom)
    const travel=i===layers.length?real(0):
      product(real(2*Math.PI*layers[i].thickness_nm/w),product(q[i+1],freq))
    const back=product(r,square(wave(travel)))
    const den=plus(one,product(f,back))
    // Sum log derivatives of local factors. An arbitrarily long
    // matched spacer contributes its unwrapped propagation directly.
    const factor=ratio(plus(Y[i],Y[i]),product(bottom,den))
    const step=phase(factor)
    logSlope+=div(factor[1],factor[0])[0]-travel[1][1]
    transmitted=add(transmitted,add(step,[travel[1][0],2*travel[2][0]]))
    r=ratio(plus(f,back),den)
  }
  function answer(z,[g,h]){
    if(Math.hypot(...z)<=floor)return empty("undefined_phase")
    const gd_fs=g/omega,gdd_fs2=h/(omega*omega)
    return [gd_fs,gdd_fs2].every(Number.isFinite)?
      {status:"local",gd_fs,gdd_fs2}:empty("numerical_failure")
  }
  const out={r:answer(center.r,phase(r)),t:answer(center.t,transmitted)}
  function attach(row,slope){
    if(row.status==="local"&&Number.isFinite(slope/omega))
      row.power_log_amplitude_slope_fs=slope/omega
  }
  attach(out.r,div(r[1],r[0])[0])
  // Power-normalized transmission has an additional sqrt(Yout/Yin).
  const exit=Y.at(-1)
  if(center.indices.at(-1)[1]===0&&exit[0][0]>0&&exit[0][1]===0)
    attach(out.t,logSlope+.5*(exit[1][0]/exit[0][0]-Y[0][1][0]/Y[0][0][0]))
  return out
}
