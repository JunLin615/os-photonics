'use strict'
const {indexAt}=require('./materials.cjs')
const layerLoss=require('./layerloss.cjs')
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
  return (d,termination)=>{
    let r=interfaces[N],t=add(one,r),terminal
    if(quantity==='A'&&termination!==undefined){
      // Mean reflection seen from the substrate side of the final
      // interface. Only finite layers contribute to this loss.
      const den=add(one,mul(r,termination))
      terminal=div(sub(one,mul(r,r)),mul(den,den))
      r=div(add(r,termination),den)
    }
    const tape=[]
    let loss=0
    for (let i=N-1;i>=0;i--) {
      const a=interfaces[i],g=rates[i]
      const phase=g[1]*d[i]
      const p=scale([Math.cos(phase),Math.sin(phase)],Math.exp(g[0]*d[i]))
      const pp=mul(p,p),z=mul(pp,r),den=add(one,mul(a,z))
      const u=div(add(one,a),den),v=div(sub(one,mul(a,a)),mul(den,den))
      const downstream=r
      r=div(add(a,z),den)
      t=mul(t,mul(u,p))
      // dr/dz=v, dt/dz=−t a/den at fixed one-way p.
      const dz=scale(mul(z,g),2),s=div(mul(t,a),den)
      tape[i]={rd:mul(v,dz),td:sub(mul(t,g),mul(s,dz)),
        rr:mul(v,pp),tr:mul(s,pp),tt:mul(u,p)}
      if(quantity==='A'){
        // Loss per unit tangential field at this interface. In the
        // current layer the incident amplitudes are u and u B.
        const n=media[i+1],q=modes[i+1].q,k0=2*Math.PI/w
        const B=mul(p,downstream),kd=k0*d[i]
        const here=layerLoss(n,q,kd,one,B,sx,polarization)
        const weight=norm(u), transmitted=norm(p)*loss
        loss=weight*(here+transmitted)
        const {dB,dd}=partial(n,q,kd,k0,sx,polarization,B)
        // With real differentials written Re(coefficient * variation),
        // d log u = -a dz/den and dB = p dr_next + g B dd.
        const feedback=scale(div(a,den),-2*loss)
        const row=tape[i]
        row.loss_d=weight*(dd+mul(dB,mul(g,B))[0]+2*g[0]*transmitted)+mul(feedback,dz)[0]
        row.loss_r=add(scale(mul(dB,p),weight),mul(feedback,pp))
        row.loss_next=weight*norm(p)
      }
    }
    if(quantity==='A'){
      const gradient=new Float64Array(N)
      let ar=zero,al=1/modes[0].y[0]
      const value=loss*al
      for(const [i,row] of tape.entries()){
        gradient[i]=mul(ar,row.rd)[0]+al*row.loss_d
        ar=add(mul(ar,row.rr),scale(row.loss_r,al))
        al*=row.loss_next
      }
      if(!(value>=0&&value<=1+1e-9&&gradient.every(Number.isFinite)))
        throw new RangeError('Unresolved absorption gradient')
      return terminal?{value,gradient,load_slope:mul(ar,terminal)}:{value,gradient}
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
    const value=quantity==='T'?T:R
    const sign=2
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

// Differentiate integrated layer dissipation at fixed backward entrance
// field B. The two depth integrals have derivatives exp(-2v) and
// exp(-v)(cos u - v sinc u) with respect to k0 d.
function partial(n,q,kd,k0,sx,pol,B){
  if(n[1]===0)return {dB:zero,dd:0}
  const axial=pol==='p'?sx*sx/norm(q):0
  const x=kd*q[0],y=kd*q[1],decay=Math.exp(-y)
  const sinc=x?Math.sin(x)/x:1
  const self=y?-Math.expm1(-2*y)/(2*y):1
  const factor=2*n[0]*n[1]
  const dB=scale(add(scale([B[0],-B[1]],(1+axial)*self),
    [(1-axial)*decay*sinc,0]),2*kd*factor)
  const dd=k0*factor*((1+axial)*(1+norm(B))*decay*decay+
    2*(1-axial)*B[0]*decay*(Math.cos(x)-y*sinc))
  return {dB,dd}
}
