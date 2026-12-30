'use strict'
// Radially graded, nonmagnetic sphere in vacuum, exp(-i omega t).
const mie=require('./mie.cjs')
const add=([a,b],[x,y])=>[a+x,b+y]
const sub=([a,b],[x,y])=>[a-x,b-y]
const scale=([a,b],w)=>[a*w,b*w]
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const norm=([a,b])=>a*a+b*b
const div=([a,b],[x,y])=>[(a*x+b*y)/(x*x+y*y),(b*x-a*y)/(x*x+y*y)]
const one=[1,0]
function check(ok,msg){if(!ok)throw Error(msg)}
function index(n){
  if(typeof n==='number')n=[n,0]
  check(Array.isArray(n)&&n.length===2&&n.every(Number.isFinite)&&n[0]>=.5&&
    n[1]>=0&&n[1]<=.5&&norm(n)<=16,'Expected bounded passive index')
  return n
}
// y is the Riccati radial function and p is epsilon for electric modes,
// unity for magnetic. Evolve (y,r y_prime/p)/r^(l+1) in log radius.
function channel(shells,k,l,electric,steps,psi,chi){
  const p0=electric?mul(shells[0].a,shells[0].a):one
  const outer=shells.at(-1).right,parts=[]
  let state=[one,div([l+1,0],p0)]
  const advance=([u,v],[du,dv],h)=>[add(u,scale(du,h)),add(v,scale(dv,h))]
  for(const {left,right,a,b} of shells){
    const start=left||right*1e-4
    const length=Math.log(right/start)
    const count=Math.max(steps,Math.ceil(length*steps)),h=length/count
    // Positive local dissipation per log radius, before exterior scaling.
    // Integrate the leading regular power law inside the starting radius.
    const eps0=mul(a,a)
    let area=left?0:(start/outer)**(2*l+1)*eps0[1]*
      (electric?(l+1)/norm(eps0):(k*start)**2/(2*l+3))
    function f(r,[u,v],weight){
      const n=add(a,scale(sub(b,a),(r-left)/(right-left)))
      const eps=mul(n,n),p=electric?eps:one
      const g=div(sub([l*(l+1),0],scale(eps,(k*r)**2)),p)
      const density=electric?norm(v)+l*(l+1)*norm(u)/norm(eps):(k*r)**2*norm(u)
      area+=weight*h/6*(r/outer)**(2*l+1)*eps[1]*density
      return [sub(mul(p,v),scale(u,l+1)),sub(mul(g,u),scale(v,l))]
    }
    for(let j=0;j<count;j++){
      const r=start*Math.exp(j*h),mid=r*Math.exp(h/2)
      const A=f(r,state,1),B=f(mid,advance(state,A,h/2),2)
      const C=f(mid,advance(state,B,h/2),2),D=f(r*Math.exp(h),advance(state,C,h),1)
      state=state.map((v,i)=>add(v,scale(add(add(A[i],D[i]),scale(add(B[i],C[i]),2)),h/6)))
    }
    parts.push(area)
  }
  const x=k*shells.at(-1).right
  const [u,v]=state,w=add(v,scale(u,l))
  const residual=z=>sub(scale(w,z[l]),scale(u,x*z[l-1]))
  const a=residual(psi),b=residual(chi)
  const denom=sub(a,[-b[1],b[0]]),c=div(a,denom)
  const loss=c[0]-norm(c)
  check(c.every(Number.isFinite)&&loss>=-1e-10,'Unresolved radial channel')
  return {c,loss,parts:parts.map(value=>value*x/norm(denom))}
}
module.exports=function radialSphere({source,wavelength_nm,layers,max_order:L=9,angles_deg=[0,90,180],
    slit_half_deg,slit_slope,slit_phase_rad,force_tail=false,steps=32,force_irradiance_W_m2:I,counter={amplitude:[0,0]},task,...other}){
  check(typeof force_tail==="boolean"&&!Object.keys(other).length&&typeof source==='string'&&source.trim()&&
    Array.isArray(angles_deg)&&angles_deg.every(x=>Number.isFinite(x)&&x>=0&&x<=180)&&
    Number.isFinite(wavelength_nm)&&wavelength_nm>0&&Number.isFinite(I)&&I>0&&
    Array.isArray(layers)&&layers.length>=1&&layers.length<=12&&
    Number.isInteger(L)&&L>=1&&L<=16&&Number.isInteger(steps)&&steps>=16&&steps<=256&&
    Array.isArray(counter?.amplitude)&&counter.amplitude.length===2&&
    counter.amplitude.every(Number.isFinite)&&Object.keys(counter).length===1,
    'Expected radial profile, source, positive vacuum illumination and bounded integration')
  let radius=0
  const shells=layers.map(({outer_nm:right,n,outer_n,...extra})=>{
    const left=radius
    check(!Object.keys(extra).length&&Number.isFinite(right)&&right>left&&
      (left||outer_n===undefined),'Use increasing radii and a constant central layer')
    radius=right
    const a=index(n)
    return {left,right,a,b:outer_n===undefined?a:index(outer_n)}
  })
  const k=2*Math.PI/wavelength_nm,x=k*radius
  check(x>=.05&&x<=4&&shells[0].right/radius>=.001&&
    shells.every(({a,b})=>x*Math.max(Math.hypot(...a),Math.hypot(...b))<=8),
    'Expected x in [0.05,4], core ratio >=0.001 and internal size <=8')
  const {psi,chi}=mie.external(x,L)
  const layer_absorption_nm2=shells.map(()=>0)
  const terms=Array.from({length:L},(_,i)=>{
    const l=i+1
    const A=channel(shells,k,l,true,steps,psi,chi)
    const B=channel(shells,k,l,false,steps,psi,chi)
    const z=scale(counter.amplitude,l%2?1:-1)
    const e=norm(add(one,z)),m=norm(sub(one,z))
    for(let j=0;j<shells.length;j++)
      layer_absorption_nm2[j]+=2*Math.PI*(2*l+1)/k**2*(e*A.parts[j]+m*B.parts[j])
    return {l,a:A.c,b:B.c,electric_loss:A.loss,magnetic_loss:B.loss}
  })
  const standing=mie.pair(terms,k,I,counter.amplitude,2*L+4,angles_deg)
  if(force_tail)standing.truncation=require("./radialTail.cjs")(shells,k,L,standing,counter.amplitude)
  check((slit_slope===undefined&&slit_phase_rad===undefined)||slit_half_deg!==undefined,"Specify a slit")
  if(slit_half_deg!==undefined){
    const roots=Array.from({length:L+1},(_,i)=>180*(i+.5)/(L+1))
    const samples=mie.pair(terms,k,I,counter.amplitude,2*L+4,roots).angular
    standing.slit=require('./radialSlit.cjs')(angles_deg,slit_half_deg,samples,slit_slope,slit_phase_rad)
  }
  const integrated=layer_absorption_nm2.reduce((s,a)=>s+a,0)
  check(Number.isFinite(integrated),'Unresolved radial loss integral')
  return {source,radius_nm:radius,max_order:L,steps,terms,standing,layer_absorption_nm2,
    layer_absorbed_W:layer_absorption_nm2.map(a=>a*I*1e-18),
    volume_minus_optical_nm2:integrated-standing.absorption_nm2}
}
