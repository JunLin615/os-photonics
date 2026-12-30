'use strict'
// Full-period bin amplitudes carry sqrt(J/m). Normal incidence only.
// Damping is quadratic in each Lorentz oscillator velocity, summed
// incoherently over independent oscillators and Cartesian components.
const c=299.792458
const mul=([a,b],[x,y])=>[a*x-b*y,b*x+a*y]
const corr=([a,b],[x,y])=>[a*x+b*y,b*x-a*y]
const add=([a,b],[x,y])=>[a+x,b+y]
function integral(a,b,z,h){
  // Integral of exp((-a+i b)z) over the depth interval.
  const v=Math.exp(-a*z),u=b*z
  const start=[v*Math.cos(u),v*Math.sin(u)]
  const d=a*a+b*b
  const rest=mul(start,[a/d,b/d])
  if(h===Infinity)return rest
  const t=b*h,f=Math.exp(-a*h)
  return mul(rest,[-Math.expm1(-a*h)+2*f*Math.sin(t/2)**2,-f*Math.sin(t)])
}
module.exports=function depthGates(load,bins,input,period,edges,gates){
  if(load.model!=='lorentz'||!Array.isArray(gates)||!gates.length||gates.length>128||
     gates.some(g=>!Array.isArray(g)||g.length!==2||!g.every(Number.isFinite)||
       g[0]>=g[1]||g[0]<-period/2||g[1]>period/2)||
     bins.length**2*(edges.length+load.terms.length)>2e6)
    throw Error('Require Lorentz damping, bounded gates in one period and small depth grid')
  const modes=bins.map(({t,substrate_n:[n,k],omega_rad_fs:w},i)=>{
    const E=t.map(row=>row.reduce((v,z,j)=>add(v,mul(z,input[i][j])),[0,0])
      .map(x=>x/Math.sqrt(n)))
    const velocity=load.terms.flatMap(([f,wavelength,g])=>{
      const w0=2*Math.PI*c/wavelength,r=w/w0,a=1-r*r,b=g*r
      const weight=w*Math.sqrt(g*f/(w0*c))/(a*a+b*b)
      return E.map(z=>mul(z,[a*weight,b*weight]))
    })
    return {alpha:w*k/c,beta:w*n/c,velocity,E,H:E.map(z=>mul([n,k],z)),w}
  })
  const beats=edges.map(()=>bins.map(()=>[0,0]))
  const stored=bins.map(()=>[0,0]),flux=bins.map(()=>[0,0])
  const dot=(u,v)=>u.reduce((s,z,l)=>add(s,corr(z,v[l])),[0,0])
  const scale=([x,y],f)=>[f*x,f*y]
  modes.forEach((m,i)=>{
    for(let j=0;j<=i;j++){
      const n=modes[j],a=m.alpha+n.alpha,b=m.beta-n.beta
      const overlap=m.velocity.reduce((v,z,k)=>add(v,corr(z,n.velocity[k])),[0,0])
      // H is impedance-scaled with the common transverse rotation undone.
      const d=i-j
      flux[d]=add(flux[d],scale(add(dot(m.E,n.H),dot(m.H,n.E)),.5))
      let density=scale(add(scale(dot(m.E,n.E),load.epsilon_inf??1),dot(m.H,n.H)),.5/c)
      for(let k=0;k<m.velocity.length;k++){
        const [,wavelength,g]=load.terms[k>>1],w0=2*Math.PI*c/wavelength
        const factor=(1+w0*w0/(m.w*n.w))/(2*g*w0)
        density=add(density,scale(corr(m.velocity[k],n.velocity[k]),factor))
      }
      stored[d]=add(stored[d],mul(density,integral(a,b,0,Infinity)))
      edges.forEach((z,l)=>{
        const h=l+1===edges.length?Infinity:edges[l+1]-z
        beats[l][i-j]=add(beats[l][i-j],mul(overlap,integral(a,b,z,h)))
      })
    }
  })
  function energy(t){
    const p=2*Math.PI*t/period
    return stored.reduce((v,[x,y],d)=>v+(d?2*(x*Math.cos(d*p)+y*Math.sin(d*p)):x),0)/period
  }
  return gates.map(([lo,hi])=>{
    const fraction=(hi-lo)/period,phase=Math.PI*(hi+lo)/period
    let status="integrated"
    function integrate(row){
      let value=row[0][0]
      for(let d=1;d<row.length;d++){
        const [x,y]=row[d],z=Math.PI*d*fraction
        const sinc=fraction===1?0:z===0?1:Math.sin(z)/z
        value+=2*sinc*(x*Math.cos(d*phase)+y*Math.sin(d*phase))
      }
      if(row!==flux && value<=1e-11*row[0][0])status="cancellation_limited"
      return fraction*value
    }
    const loss=beats.map(integrate),entered_J_m=integrate(flux)
    const dissipated_J_m=loss.reduce((s,x)=>s+x,0)
    const initial_J_m=energy(lo),final_J_m=energy(hi)
    const closure_J_m=entered_J_m-dissipated_J_m-(final_J_m-initial_J_m)
    if(Math.abs(closure_J_m)>1e-9*flux[0][0] || Math.min(initial_J_m,final_J_m)<-1e-10*flux[0][0])
      status="energy_unresolved"
    const tail_J_m=loss.pop()
    return {range_fs:[lo,hi],slices_J_m:loss,tail_J_m,status,
      entered_J_m,dissipated_J_m,initial_J_m,final_J_m,closure_J_m}
  })
}
