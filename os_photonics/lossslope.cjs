'use strict'
const {indexAt}=require('./materials.cjs')
const one=[1,0], zero=[0,0]
const add=([a,b],[x,y])=>[a+x,b+y]
const sub=([a,b],[x,y])=>[a-x,b-y]
const mul=([a,b],[x,y])=>[a*x-b*y,b*x+a*y]
const scale=([x,y],s)=>[s*x,s*y]
const norm=([x,y])=>x*x+y*y
const div=(u,v)=>scale(mul(u,[v[0],-v[1]]),1/norm(v))

// Complex sensitivities are analytic until the final power measurement.
// Carry adjoints for reflection and transmission without dividing by
// either amplitude, even in the opaque or antireflection limit.
module.exports=function compile(stack,{wavelength_nm:w,polarization,angle_deg},quantity) {
  const {layers,incident_n=1,substrate_n}=stack
  const media=[incident_n,...layers.map(l=>l.n),substrate_n].map(m=>indexAt(m,w))
  const sx=media[0][0]*Math.sin(angle_deg*Math.PI/180)
  const modes=media.map(n=>{
    const e=mul(n,n), [a,b]=sub(e,[sx*sx,0])
    const h=Math.hypot(a,b)
    if (!(h>1e-14)) throw new RangeError('Cutoff in search')
    const v=Math.sqrt((h+Math.abs(a))/2)
    const q=a>=0?[v,b/(2*v)]:[b/(2*v),v]
    return {q,y:polarization==='s'?q:div(e,q)}
  })
  const flux=modes.at(-1).y[0]/modes[0].y[0]
  const interfaces=modes.slice(1).map(({y},i)=>div(sub(modes[i].y,y),add(modes[i].y,y)))
  const rates=layers.map((_,i)=>mul([0,2*Math.PI/w],modes[i+1].q))
  const N=rates.length
  return d=>{
    let r=interfaces[N],t=add(one,r)
    const tape=[]
    for (let i=N-1;i>=0;i--) {
      const a=interfaces[i],g=rates[i]
      const phase=g[1]*d[i]
      const p=scale([Math.cos(phase),Math.sin(phase)],Math.exp(g[0]*d[i]))
      const pp=mul(p,p),z=mul(pp,r),den=add(one,mul(a,z))
      const u=div(add(one,a),den),v=div(sub(one,mul(a,a)),mul(den,den))
      r=div(add(a,z),den)
      t=mul(t,mul(u,p))
      // dr/dz=v, dt/dz=−t a/den at fixed one-way p.
      const dz=scale(mul(z,g),2),s=div(mul(t,a),den)
      tape[i]={rd:mul(v,dz),td:sub(mul(t,g),mul(s,dz)),
        rr:mul(v,pp),tr:mul(s,pp),tt:mul(u,p)}
    }
    const R=norm(r),T=norm(t)*flux
    if (quantity==='amplitudes') {
      const derivatives=[]
      // Product of the outer triangular Jacobians [[a,0],[b,c]].
      let a=one,b=zero,c=one
      for (const {rd,td,rr,tr,tt} of tape) {
        derivatives.push({dr:mul(a,rd),dt:add(mul(b,rd),mul(c,td))})
        a=mul(a,rr)
        b=sub(mul(b,rr),mul(c,tr))
        c=mul(c,tt)
      }
      return {r,t,derivatives,flux}
    }
    const value=quantity==='A'?1-R-T:quantity==='T'?T:R
    const sign=quantity==='A'?-2:2
    let ar=quantity==='T'?zero:scale([r[0],-r[1]],sign)
    let at=quantity==='R'?zero:scale([t[0],-t[1]],sign*flux)
    const gradient=new Float64Array(N)
    for (let i=0;i<N;i++) {
      const {rd,td,rr,tr,tt}=tape[i]
      gradient[i]=add(mul(ar,rd),mul(at,td))[0]
      ar=sub(mul(ar,rr),mul(at,tr))
      at=mul(at,tt)
    }
    if (!(value>=-1e-9 && value<=1+1e-9 && gradient.every(Number.isFinite)))
      throw new RangeError('Unresolved power gradient')
    return {value,gradient}
  }
}
