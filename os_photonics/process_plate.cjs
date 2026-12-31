'use strict'
const {indexAt}=require('./materials.cjs')
const {real,one,plus,scale,times,ratio,longitudinal,unresolved}=require('./transdisk.cjs').disk
const sub=(a,b)=>plus(a,scale(b,-1))
const conj=([x,y,r])=>[x,-y,r]
const norm=z=>times(z,conj(z))
const zero=real(0)

// Tangential E and H, with unit forward E in the entrance medium.
// load is backward / forward E at the coating's output plane.
function face(media,load=zero,span){
  let r=load,t=one
  const interfaces=[]
  const last=media.length-1
  for(let i=last-1;i>=0;i--){
    const {y:u}=media[i],{y:v}=media[i+1]
    const p=i+1===last?one:media[i+1].p
    const f=ratio(sub(u,v),plus(u,v)),b=times(r,times(p,p))
    const den=plus(one,times(f,b))
    r=ratio(plus(f,b),den)
    const step=ratio(times(plus(one,f),p),den)
    t=times(t,step)
    interfaces[i]={step,r}
  }
  let loss=zero
  if(span&&span[0]<span[1]){
    let forward=one
    for(let i=0;i<=span[1];i++){
      const {step,r}=interfaces[i]
      if(i===span[0]||i===span[1]){
        const e=times(forward,plus(one,r)),h=times(media[i].y,times(forward,sub(one,r)))
        const flux=ratio(times(e,conj(h)),media[0].y)
        loss=i===span[0]?flux:sub(loss,flux)
      }
      forward=times(forward,step)
    }
  }
  return {r,t,T:times(norm(t),ratio(media[last].y,media[0].y)),loss}
}

function ray(stack,row,span,errors){
  const {substrate_thickness_nm:d,alpha_power_m_inv:alpha=0,layers,back_layers=[]}=stack
  const {wavelength_nm:w,polarization,angle_deg,coherence:mu=stack.coherence}=row
  const index=m=>indexAt(m,w)
  const [n0,k0]=index(stack.incident_n??1),[ns,ks]=index(stack.substrate_n),[ne,ke]=index(stack.exit_n??1)
  const x=n0*Math.sin(angle_deg*Math.PI/180)
  if(!(Number.isFinite(d)&&d>0&&Number.isFinite(alpha)&&alpha>=0&&
       Number.isFinite(mu)&&mu>=0&&mu<=1&&!stack.critical_exit&&
       k0===0&&ks===0&&ke===0&&Math.abs(x)<Math.min(ns,ne)))
    throw new RangeError('Check plate thickness, attenuation, coherence and real propagating ports')
  const shift=row.coherence_error
  if(shift&&(mu-Math.abs(shift.delta)<0||mu+Math.abs(shift.delta)>1))
    throw new RangeError('Coherence must remain in [0,1] over the entire error axis')
  const c=Math.sqrt(1-(x/ns)**2),exponent=-alpha*d*1e-9/c,P=Math.exp(exponent)
  const phase=mu===0?0:4*Math.PI*ns*c*d/w
  const round=scale([Math.cos(phase),Math.sin(phase),1e-13*(1+phase)],P)
  const m=layers.length
  const films=layers.concat(back_layers).map(({n},i)=>{
    const [a,b]=index(n),e=errors[i]
    if(e&&!(a>Math.abs(e.delta_n)&&b>=Math.abs(e.delta_k)))
      throw new RangeError('Film shifts must remain passive at each ray')
    return [a,b]
  })
  const front=span&&[span[0],Math.min(m,span[1])]
  const reverse=span&&[m-front[1],m-front[0]]
  const rear=span&&[Math.max(0,span[0]-m),span[1]-m]
  return (boxes,process)=>{
    function mode(n){
      const eps=times(n,n),q=longitudinal(sub(eps,real(x*x)))
      return {q,y:polarization==='s'?q:ratio(eps,q)}
    }
    try{
      if(!(phase<1e7))throw unresolved
      const modes=films.map(([a,b],i)=>{
        const e=errors[i]
        let n=[a,b,0]
        if(e){
          const [l,h]=process[e.coordinate],z=(l+h)/2
          n=[a+z*e.delta_n,b+z*e.delta_k,(h-l)/2*Math.hypot(e.delta_n,e.delta_k)]
        }
        const {q,y}=mode(n),[l,h]=boxes[i]
        const [u,v,r]=times(q,[Math.PI*(l+h)/w,0,Math.PI*(h-l)/w])
        if(!(u<1e7))throw unresolved
        // Along a segment of passive phases |d exp(i z)/dz| <= 1.
        const p=[Math.exp(-v)*Math.cos(u),Math.exp(-v)*Math.sin(u),r+1e-13*(1+u)]
        return {y,p}
      })
      const substrate=mode(real(ns))
      const left=[mode(real(n0)),...modes.slice(0,m),substrate]
      const right=[substrate,...modes.slice(m),mode(real(ne))]
      const F=face(left),V=face(left.slice().reverse(),zero,reverse),B=face(right,zero,rear)
      // Average over Z with E[Z^j]=mu^|j|. The mean field sees
      // load mu*L. Fluctuations illuminate the front in reverse.
      const [l,h]=shift?process[shift.coordinate]:[0,0]
      const slope=shift?.delta??0
      const coherence=[mu+slope*(l+h)/2,0,Math.abs(slope)*(h-l)/2]
      const L=times(B.r,round),g=times(V.r,L),D=norm(sub(one,times(g,coherence)))
      const variance=mu===1?zero:ratio(sub(one,norm(coherence)),times(sub(one,norm(g)),D))
      const mean=face(left,times(L,coherence),front)
      const residual=times(F.T,times(norm(L),variance))
      const forward=times(F.T,plus(ratio(one,D),times(norm(g),variance)))
      const R=plus(norm(mean.r),times(V.T,residual))
      const T=scale(times(forward,B.T),P)
      const substrate_A=scale(times(forward,plus(one,scale(norm(B.r),P))),-Math.expm1(exponent))
      const powers={R,T,A:sub(one,plus(R,T)),substrate_A}
      if(span)powers.selected_A=plus(plus(mean.loss,times(residual,V.loss)),scale(times(forward,B.loss),P))
      return powers
    }catch(e){if(e!==unresolved)throw e}
    return null
  }
}

module.exports=function plate(stack,rows,total,span,errors=[]){
  const terms=rows.map(r=>({evaluate:ray(stack,r,span,errors),weight:r.weight/total}))
  return (boxes,process)=>{
    const result={R:[0,0],T:[0,0],A:[0,0],substrate_A:[0,0]}
    if(span)result.selected_A=[0,0]
    const pad=1e-10*(1+boxes.length)
    for(const {evaluate,weight} of terms){
      const powers=evaluate(boxes,process)
      for(const [key,range] of Object.entries(result)){
        const [x,,r]=powers?powers[key]:[.5,0,.5]
        const lo=Math.max(0,x-r-pad),hi=Math.min(1,x+r+pad)
        if(lo<=hi){range[0]+=lo*weight;range[1]+=hi*weight}
        else range[1]+=weight
      }
    }
    return result
  }
}
