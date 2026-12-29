'use strict'

// Frequency-domain control for the 2D Yee stencil. This is the exact
// outgoing lattice problem at one frequency, without a finite pulse.
const reduce = require('./block.cjs')
const pi = Math.PI, Z0 = 376.730313668
const array = (n,f)=>Array.from({length:n},(_,i)=>f(i))
const add = ([a,b],[c,d])=>[a+c,b+d]
const sub = ([a,b],[c,d])=>[a-c,b-d]
const mul = ([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const scale = ([a,b],f)=>[a*f,b*f]
const abs2 = ([a,b])=>a*a+b*b
const phase = x=>[Math.cos(x),Math.sin(x)]
const zero=[0,0], one=[1,0]

module.exports = function harmonic(model,h,S) {
  const {wavelength_nm:w,period_nm:P,thickness_nm:d,fill,shift_nm,ridge,groove,
    polarization}=model
  const N=Math.round(P/h), D=Math.round(d/h)
  if (N>96 || (D+2)*N**3>8e6) throw new RangeError('Harmonic strip block budget exceeded')
  const tm=polarization==='p', om=pi*S*h/w
  const k=S===0 ? 2*pi*h/w : 2*Math.sin(om)/S
  const normal=2*Math.asin(k/2)
  const width=Math.round(fill*N), start=Math.round((N-width)/2+shift_nm/h)
  const vacuum=array(N,()=>one)
  const material=array(N,x=>{
    const m=((x-start)%N+N)%N<width ? ridge : groove
    return [m.n*m.n,Z0*m.sigma_S_m*h*1e-9*Math.cos(om)/k]
  })
  const eps=z=>z>0 && z<=D ? material : vacuum
  function face(a,b) {
    if (!tm) return one
    const [r,i]=add(a,b)
    return scale([r,-i],2/(r*r+i*i))
  }
  const modes=array(N,j=>{
    const m=j-Math.floor(N/2)
    const b=k*k/4-Math.sin(pi*m/N)**2
    const a=1-(m*w/P)**2
    if (Math.abs(b)<1e-12 || (a>0)!==(b>0)) throw new RangeError('Unresolved cutoff')
    const kz=b>0 ? 2*Math.asin(Math.sqrt(b)) : null
    const step=b>0 ? phase(kz) : [Math.exp(-2*Math.asinh(Math.sqrt(-b))),0]
    return {m,kz,step,q:Math.sqrt(Math.max(a,0))}
  })
  // Maps a vacuum trace to its adjacent outward ghost plane. All
  // evanescent harmonics use the decaying root of the lattice dispersion.
  const kernel=array(N,j=>scale(modes.reduce((s,{m,step})=>
    add(s,mul(step,phase(2*pi*m*j/N))),zero),1/N))
  const incident=phase(-normal/2)
  const drive=mul([0,2*Math.sin(normal)],incident)
  const blocks=[]
  for (let z=0;z<=D+1;z++) {
    const e=eps(z)
    const next=e.map((v,i)=>face(v,eps(z+1)[i]))
    const rows=array(N,i=>{
      const row=array(2*N+1,()=>zero)
      row[i]=scale(tm ? one : e[i],k*k)
      row[N+i]=one
      for (const j of [(i+1)%N,(i+N-1)%N]) {
        const a=face(e[i],e[j])
        row[j]=a
        row[i]=sub(row[i],a)
      }
      const a=face(e[i],eps(z-1)[i])
      row[i]=sub(row[i],add(a,next[i]))
      if (z===0 || z===D+1) {
        for (let j=0;j<N;j++) row[j]=add(row[j],kernel[(i-j+N)%N])
      }
      if (!z) row[2*N]=drive
      else {
        const previous=blocks[z-1][i]
        for (let j=0;j<N;j++) row[j]=sub(row[j],mul(a,previous[j]))
        row[2*N]=scale(mul(a,previous[N]),-1)
      }
      return row
    })
    const inverse=reduce(rows)
    for (const row of inverse) for (let j=0;j<N;j++) row[j]=mul(row[j],next[j])
    blocks.push(inverse)
  }
  const U=[]
  for (let z=D+1;z>=0;z--) U[z]=blocks[z].map(row=>{
    let v=row[N]
    if (z<=D) for (let j=0;j<N;j++) v=sub(v,mul(row[j],U[z+1][j]))
    return v
  })
  let R=0,T=0,out=0,A=0
  const orders=modes.filter(o=>o.kz!==null).map(({m,kz,q})=>{
    function field(values,front) {
      let sum=zero
      for (let i=0;i<N;i++) sum=add(sum,mul(front ? sub(values[i],incident) : values[i],
        phase(-2*pi*m*((i+0.5)/N-0.5))))
      return scale(mul(sum,phase(-kz/2)),1/N)
    }
    const u=field(U[0],true), v=field(U[D+1],false)
    const Pr=q*abs2(u), Pt=q*abs2(v)
    R+=Pr
    T+=Pt
    out+=(abs2(u)+abs2(v))*Math.sin(kz)/Math.sin(normal)
    return {m,r:scale(u,tm ? -q : 1),t:scale(v,tm ? q : 1),R:Pr,T:Pt}
  })
  // Count the electric-field sites exactly once, including both TM
  // interface half-cells. Conductivity is time-centred in Ampere's law.
  for (let z=0;z<=D+1;z++) for (let i=0;i<N;i++) {
    const e=eps(z)[i]
    if (!tm) A+=e[1]*abs2(U[z][i])
    else {
      function edge(y,j) {
        const f=eps(y)[j]
        A+=0.5*(e[1]+f[1])*abs2(mul(face(e,f),sub(U[y][j],U[z][i])))/(k*k)
      }
      edge(z,(i+1)%N)
      if (z<=D) edge(z+1,i)
    }
  }
  A*=k/(Math.cos(om)*N)
  return {R,T,A,orders,balance_error:1-R-T-A,
    discrete_balance_error:1-out-A*Math.cos(om)/Math.cos(normal/2)}
}
