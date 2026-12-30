'use strict'
const compile=require('./lossslope.cjs')
const {indexAt}=require('./materials.cjs')
const zero=[0,0],one=[1,0]
const scale=([a,b],s)=>[a*s,b*s]
const add=([a,b],[c,d])=>[a+c,b+d]
const mul=([a,b],[c,d])=>[a*c-b*d,b*c+a*d]
const dot=([a,b],[x,y])=>a*x+b*y
const norm=x=>dot(x,x)
const product=(a,b,c,d)=>mul(mul(a,b),mul(c,d))

// Partial coherence averages the returning amplitude and its squared
// magnitude differently. K is E[|Z/(1-gZ)|²], M is E[Z/(1-gZ)].
module.exports=function plate(stack,row,quantity) {
  const {layers,back_layers=[],substrate_n,incident_n=1,exit_n=1,
    substrate_thickness_nm:h,alpha_power_m_inv:alpha=0}=stack
  const mu=row.coherence===undefined?stack.coherence:row.coherence
  const {wavelength_nm:w,angle_deg,polarization}=row
  const [n0,k0]=indexAt(incident_n,w),[ns,ks]=indexAt(substrate_n,w)
  const s=n0*Math.sin(angle_deg*Math.PI/180)/ns
  if (!(k0===0&&ks===0&&Math.abs(s)<1&&Number.isFinite(h)&&h>0&&
    Number.isFinite(alpha)&&alpha>=0&&Number.isFinite(mu)&&mu>=0&&mu<=1))
    throw new RangeError('Invalid finite plate')
  const cos=Math.sqrt(1-s*s),P=Math.exp(-alpha*h*1e-9/cos)
  const phase=mu===0?0:4*Math.PI*ns*cos*h/w
  const round=scale([Math.cos(phase),Math.sin(phase)],P)
  const inward={wavelength_nm:w,angle_deg:Math.asin(s)*180/Math.PI,polarization}
  const f=compile(stack,row,'amplitudes')
  const rev=compile({layers:layers.slice().reverse(),incident_n:ns,substrate_n:n0},inward,'amplitudes')
  const back=compile({layers:back_layers,incident_n:ns,substrate_n:exit_n},inward,'amplitudes')
  const N=layers.length
  const loss=quantity==='A'&&{
    mean:compile(stack,row,'A'),
    reverse:compile({layers:layers.slice().reverse(),incident_n:ns,substrate_n:n0},inward,'A'),
    rear:compile({layers:back_layers,incident_n:ns,substrate_n:exit_n},inward,'A')
  }
  return thickness=>{
    const d=thickness.slice(0,N)
    const flipped=d.slice().reverse()
    const F=f(d),V=rev(flipped),B=back(thickness.slice(N))
    const g=mul(mul(V.r,B.r),round), H=product(F.t,V.t,B.r,round)
    const u=add(one,scale(g,-mu)),D=norm(u),gap=1-norm(g)
    if (!(D>(32*Number.EPSILON)**2&&(mu===1||gap>32*Number.EPSILON)))
      throw new RangeError('Unresolved plate feedback')
    const M=scale([u[0],-u[1]],mu/D)
    const K=mu===1?1/D:(mu*mu+(1-mu*mu)/gap)/D
    const HM=mul(H,M)
    const R=norm(F.r)+2*dot(F.r,HM)+norm(H)*K
    const factor=P*F.flux*B.flux
    const T=factor*norm(F.t)*norm(B.t)*K
    let heating
    if(loss){
      const mean=loss.mean(d,scale(mul(B.r,round),mu))
      const reverse=loss.reverse(flipped),rear=loss.rear(thickness.slice(N))
      const variance=mu===1?0:(1-mu)*(1+mu)/(gap*D)
      const attenuation=-Math.expm1(-alpha*h*1e-9/cos)
      const response=attenuation*(1+P*norm(B.r))+P*rear.value
      const reverseWeight=P*P*norm(B.r)*variance
      const total=reverseWeight*reverse.value+K*response
      const forward=norm(F.t)*F.flux
      heating={value:mean.value+forward*total,derivative(j,dt,rb,dg,dK){
        const dMean=(mean.gradient[j]??0)+mul(mean.load_slope,scale(mul(rb,round),mu))[0]
        const dReverse=reverse.gradient[N-1-j]??0
        const dRear=rear.gradient[j-N]??0
        const dB=2*dot(B.r,rb)
        const dVar=mu===1?0:2*variance*(dot(g,dg)/gap+mu*dot(u,dg)/D)
        const dWeight=P*P*(norm(B.r)*dVar+dB*variance)
        const dResponse=P*(attenuation*dB+dRear)
        return dMean+2*F.flux*dot(F.t,dt)*total+
          forward*(dWeight*reverse.value+reverseWeight*dReverse+dK*response+K*dResponse)
      }}
    }
    const grad=new Float64Array(thickness.length)
    for(let j=0;j<grad.length;j++) {
      const df=F.derivatives[j],dv=V.derivatives[N-1-j],db=B.derivatives[j-N]
      const dr=df?.dr??zero,dt=df?.dt??zero,rb=db?.dr??zero
      const dg=mul(add(mul(dv?.dr??zero,B.r),mul(V.r,rb)),round)
      const dH=add(product(dt,V.t,B.r,round),add(product(F.t,dv?.dt??zero,B.r,round),
        product(F.t,V.t,rb,round)))
      const dM=mul(mul(M,M),dg)
      const dK=(2*mu*dot(u,dg)*K+(mu===1?0:2*(1-mu*mu)*dot(g,dg)/(gap*gap)))/D
      const dR=2*(dot(dr,add(F.r,HM))+dot(F.r,add(mul(dH,M),mul(H,dM)))+
        dot(H,dH)*K)+norm(H)*dK
      const dT=factor*(2*K*(dot(F.t,dt)*norm(B.t)+dot(B.t,db?.dt??zero)*norm(F.t))+
        norm(F.t)*norm(B.t)*dK)
      grad[j]=quantity==='R'?dR:quantity==='T'?dT:heating.derivative(j,dt,rb,dg,dK)
    }
    const value=quantity==='R'?R:quantity==='T'?T:heating.value
    if (!(value>=-1e-9&&value<=1+1e-9&&grad.every(Number.isFinite)))
      throw new RangeError('Invalid plate power or derivative')
    return {value,gradient:grad}
  }
}
