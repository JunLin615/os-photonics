'use strict'
const add=([a,b],[c,d])=>[a+c,b+d]
const mul=([a,b],[c,d])=>[a*c-b*d,b*c+a*d]
const norm=([a,b])=>a*a+b*b
const div=(x,[a,b])=>mul(x,[a/(a*a+b*b),-b/(a*a+b*b)])
const phase=x=>[Math.cos(x),Math.sin(x)]
const one=[1,0]

// Infinite lattice outgoing spectrum of the finite contrast sources.
// Test every source against incidence from the receiving half space.
module.exports=function escape(list,step,k,m,tm,height,gap,count,illumination,bins) {
  if(!(m*step<2&&Number.isInteger(count)&&count>=1&&count<=64&&
    count*list.length<=2e5)) throw Error('Unresolved substrate radiation lattice or panel count')
  const s=tm?1/(m*m):1
  const terms=list.map(c=>({x:c.x/step,z:c.z/step-height/2-gap,F:c.source}))
  function node(q,above,complex=false) {
    const xi=2*Math.asin(step*q/2)
    const h=(1-q)*(1+q),b=2*Math.asin(step*Math.sqrt((m-q)*(m+q))/2)
    const a=h>=0?2*Math.asin(step*Math.sqrt(h)/2):2*Math.asinh(step*Math.sqrt(-h)/2)
    const ca=h>=0?Math.cos(a/2):Math.cosh(a/2),cb=Math.cos(b/2)
    const y=h>=0?[Math.tan(a/2),0]:[0,Math.tanh(a/2)]
    const v=s*Math.tan(b/2)
    const r=div(above?[y[0]-v,y[1]]:[v-y[0],-y[1]],[y[0]+v,y[1]])
    const t=mul(add(one,r),[above?ca/cb:cb/ca,0])
    let F=[0,0]
    for(const {x,z,F:source} of terms) {
      let f
      if(above) f=z<0?add(phase(a*z),mul(r,phase(-a*z))):mul(t,phase(b*z))
      else f=z>0?add(phase(-b*z),mul(r,phase(b*z))):
        mul(t,h>=0?phase(-a*z):[Math.exp(a*z),0])
      F=add(F,mul(source,mul(f,phase(-xi*x))))
    }
    if(complex)return F
    return norm(F)/(8*Math.PI*k*Math.cos(xi/2)*(above?ca:s*cb))
  }
  function integrate(n) {
    let upper=0,ordinary=0,supercritical=0
    const half=Math.PI/(4*n),d=Math.sqrt((m-1)*(m+1))
    for(let i=0;i<n;i++) for(const [u,w] of [
      [.1834346424956498,.362683783378362],[.525532409916329,.3137066458778873],
      [.7966664774136267,.2223810344533745],[.9602898564975363,.1012285362903763]
    ]) for(const sign of [-1,1]) {
      const angle=half*(2*i+1+sign*u),q=Math.sin(angle),v=Math.hypot(1,d*q)
      for(const side of [-1,1]) {
        upper+=half*w*node(side*q,true)
        ordinary+=half*w*node(side*q,false)*Math.cos(angle)/Math.sqrt((m-q)*(m+q))
        if(d>0)supercritical+=half*w*node(side*v,false)*d*q/v
      }
    }
    if(!Number.isFinite(upper+ordinary+supercritical))throw Error('Unresolved lattice spectrum')
    return {upper_nm:upper,ordinary_nm:ordinary,supercritical_nm:supercritical,
      scattering_nm:upper+ordinary+supercritical}
  }
  const coarse=integrate(count),fine=integrate(count*2)
  if(illumination) {
    // Direct spectral field has a Jacobian inverse. In the cross term
    // it cancels against d xi, and bond flux cancels the outgoing pole.
    let upper=0,lower=0
    for(const {q,d,r,t,bin} of illumination) {
      const cross=(coefficient,F)=>{
        const [x,y]=mul(d,coefficient)
        return -Math.sqrt(m/s)*(x*F[1]-y*F[0])/(2*Math.PI)
      }
      const term=cross(r,node(q,false,true))
      lower+=term
      if(bins)bins[bin].cross+=term
      if(Math.abs(q)<1)upper+=cross(t,node(q,true,true))
    }
    if(bins) {
      if((bins.length+2)*count*list.length>6e5)throw Error('Excess glass detector work')
      const {quadrature}=require('./latticepupil.cjs')
      const edge=Math.asin(1/m)
      for(const bin of bins) {
        const [l,h]=bin.range_deg.map(t=>t*Math.PI/180)
        const cuts=[l,...[-edge,edge].filter(t=>t>l&&t<h),h]
        function collect(n) {
          let sum=0
          for(let i=1;i<cuts.length;i++) {
            quadrature(cuts[i-1],cuts[i]-cuts[i-1],n,(t,w)=>{
              sum+=w*node(m*Math.sin(t),false)
            })
          }
          return sum
        }
        bin.scattered=collect(2*count)
        bin.change=Math.abs(bin.scattered-collect(count))
      }
    }
    fine.interference={upper,lower}
  }
  return {...fine,panels:count*2,change_nm:Math.max(...Object.keys(coarse).map(
    key=>Math.abs(coarse[key]-fine[key])))}
}
