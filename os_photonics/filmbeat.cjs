"use strict"
const film=require("./film.cjs"),{axial}=require("./waves.cjs")
const c=299792458,tau=2*Math.PI
const add=([x,y],[u,v])=>[x+u,y+v]
const mul=([x,y],[u,v])=>[x*u-y*v,x*v+y*u]
const scale=([x,y],s)=>[x*s,y*s]
const corr=(a,[x,y])=>mul(a,[x,-y])
const phase=t=>[Math.cos(t),Math.sin(t)]
const positive=x=>Number.isFinite(x)&&x>0
function oscillator(model,l,m){
  if(positive(model))return [[model*model,0],[0,0]]
  let stored=[model.epsilon_inf??1,0],loss=[0,0]
  for(const [B,w,g] of model.terms){
    function response(r){
      const a=1-r*r,b=g*r
      return scale([a,b],1/(a*a+b*b))
    }
    const x=w/l,y=w/m
    const cross=scale(corr(response(x),response(y)),B)
    stored=add(stored,scale(cross,1+x*y))
    loss=add(loss,scale(cross,g*tau*c*1e9/w*x*y))
  }
  return [stored,loss]
}
function components(field,l,d,amplitude){
  const [n,k]=field.q
  const t=tau*d/l
  if(!(t*n<1e7&&Number.isFinite(t*k)))throw Error("Unresolved film phase")
  return [1,-1].map(sign=>{
    const E=mul(amplitude,sign>0?field.forward_left:field.backward_right)
    const H=scale(mul(E,field.q),sign)
    return {E,H,sign,beta:n*t,decay:k*t}
  })
}
// Both waves are referenced at their incoming layer face. Integrate
// from the endpoint of larger magnitude to avoid growing exponentials.
function overlap(a,b){
  const loss=s=>(a.sign===s?a.decay:0)+(b.sign===s?b.decay:0)
  const phi=s=>(a.sign===s?a.beta:0)-(b.sign===s?b.beta:0)
  const i=loss(1)<loss(-1)?1:-1
  const [mean]=axial(loss(-i)-loss(i),phi(-i)-phi(i))
  return scale(mul(phase(phi(i)),mean),Math.exp(-loss(i)))
}
function propagate(u,f){
  const z=scale(phase(f*u.beta),Math.exp(-f*u.decay))
  return {E:mul(z,u.E),H:mul(z,u.H)}
}
function at(modes,x){
  return modes.reduce((s,u)=>{
    const p=propagate(u,u.sign>0?x:1-x)
    return {E:add(s.E,p.E),H:add(s.H,p.H)}
  },{E:[0,0],H:[0,0]})
}
function restrict(modes,x,y){
  return modes.map(u=>({...propagate(u,u.sign>0?x:1-y),sign:u.sign,
    beta:u.beta*(y-x),decay:u.decay*(y-x)}))
}
module.exports=function filmbeat({source,clock,window_s,incident_n=1,substrate_n=1,layers,lines,cells_per_layer=0,...extra}){
  if(![source,clock].every(s=>typeof s==="string"&&s.trim())||
    !positive(incident_n)||!positive(substrate_n)||!Array.isArray(window_s)||window_s.length!==2||
    !window_s.every(Number.isFinite)||!positive(window_s[1]-window_s[0])||
    !Array.isArray(layers)||!layers.length||!Array.isArray(lines)||!lines.length||lines.length>64||
    !Number.isInteger(cells_per_layer)||cells_per_layer<0||cells_per_layer>256||
    lines.length**2*layers.length*(cells_per_layer+1)>1e5||
    Object.keys(extra).some(k=>k!=="task")||
    !layers.every(({n,thickness_nm})=>positive(thickness_nm)&&(positive(n)||n?.model==="lorentz"))||
    lines.length**2*layers.reduce((s,r)=>s+1+(r.n.terms?.length??0),0)>1e5)
    throw Error("Use a bounded normal-incidence stack, phase clock, lines and shutter")
  const [start,end]=window_s,dt=end-start
  const seen=new Set()
  const modes=lines.map(({wavelength_nm:l,power_W:p,phase_rad,...rest})=>{
    if(!positive(p)||!Number.isFinite(phase_rad)||Math.abs(phase_rad)>1e7||seen.has(l)||Object.keys(rest).length)
      throw Error("Supply unique lines with positive watts and phase in radians")
    seen.add(l)
    const sol=film({wavelength_nm:l,layers,incident_n,substrate_n,polarization:"s"})
    const A=scale(phase(phase_rad),Math.sqrt(p))
    return {l,A,R:mul(A,sol.r),T:scale(mul(A,sol.t),Math.sqrt(substrate_n/incident_n)),
      loss_W:p*sol.A,fields:sol.fields.map((v,i)=>components(v,l,layers[i].thickness_nm,A))}
  })
  let incident_J=0,reflected_J=0,transmitted_J=0
  const entries=layers.map(()=>({initial_J:0,final_J:0,dissipated_J:0}))
  let origin=0
  const depth=layers.map(({thickness_nm:d},i)=>{
    const faces=Array.from({length:cells_per_layer+1},(_,j)=>origin+d*j/(cells_per_layer||1))
    origin+=d
    if(cells_per_layer&&faces.some((x,j)=>!Number.isFinite(x)||(j&&x<=faces[j-1])))
      throw Error("Unresolved depth grid")
    return Array.from({length:cells_per_layer},(_,j)=>({layer:i,range_nm:faces.slice(j,j+2),
      initial_J:0,final_J:0,dissipated_J:0,left_J:0,right_J:0}))
  })
  for(const a of modes)for(const b of modes){
    const freq=tau*c*1e9*((a.l-b.l)/a.l)/b.l
    const mid=freq*(start/2+end/2),half=freq*dt/2
    if(!(Math.abs(mid)+Math.abs(half)<1e7))throw Error("Unresolved shutter phase")
    const gate=scale(phase(mid),dt*(half?Math.sin(half)/half:1))
    for(const key of ["A","R","T"]){
      const v=mul(gate,corr(a[key],b[key]))[0]
      if(key==="A")incident_J+=v
      if(key==="R")reflected_J+=v
      if(key==="T")transmitted_J+=v
    }
    for(const [i,{n,thickness_nm:d}] of layers.entries()){
      const [electric,friction]=oscillator(n,a.l,b.l)
      const s=d*1e-9/(c*incident_n)
      function integrate(row,A,B,s){
        let e=[0,0],h=[0,0]
        for(const u of A)for(const v of B){
          const avg=overlap(u,v)
          e=add(e,mul(avg,corr(u.E,v.E)))
          h=add(h,mul(avg,corr(u.H,v.H)))
        }
        const stored=scale(add(mul(e,electric),h),s/2)
        row.initial_J+=mul(stored,phase(freq*start))[0]
        row.final_J+=mul(stored,phase(freq*end))[0]
        row.dissipated_J+=s*mul(gate,mul(e,friction))[0]
      }
      const A=a.fields[i],B=b.fields[i]
      integrate(entries[i],A,B,s)
      function flux(x){
        return mul(gate,corr(at(A,x).E,at(B,x).H))[0]/incident_n
      }
      for(const [j,row] of depth[i].entries()){
        const x=j/cells_per_layer,y=(j+1)/cells_per_layer
        integrate(row,restrict(A,x,y),restrict(B,x,y),s/cells_per_layer)
        row.left_J+=flux(x)
        row.right_J+=flux(y)
      }
    }
  }
  const sum=k=>entries.reduce((s,e)=>s+e[k],0)
  const initial_J=sum("initial_J"),final_J=sum("final_J"),dissipated_J=sum("dissipated_J")
  const deficit_J=incident_J-reflected_J-transmitted_J
  const closure_J=deficit_J-dissipated_J-(final_J-initial_J)
  const incoherent_J=dt*modes.reduce((s,m)=>s+m.loss_W,0)
  if(![closure_J,incoherent_J].every(Number.isFinite))throw Error("Nonfinite power balance")
  const scale_J=incident_J+reflected_J+transmitted_J+initial_J+final_J+incoherent_J
  let profile
  if(cells_per_layer){
    const cells=depth.flat()
    let worst=0,left=incident_J-reflected_J,total=0
    for(const row of cells){
      row.closure_J=row.left_J-row.right_J-row.dissipated_J-(row.final_J-row.initial_J)
      worst=Math.max(worst,Math.abs(left-row.left_J),Math.abs(row.closure_J))
      total+=row.dissipated_J
      left=row.right_J
    }
    worst=Math.max(worst,Math.abs(left-transmitted_J),Math.abs(total-dissipated_J))
    profile={cells,max_error_J:worst}
  }
  const resolved=(!profile||(profile.max_error_J<=1e-9*scale_J&&profile.cells.every(
    r=>r.initial_J>=0&&r.final_J>=0&&r.dissipated_J>=0)))&&Number.isFinite(scale_J)&&scale_J>0&&Math.abs(closure_J)<=1e-9*scale_J&&
    Math.min(incident_J,reflected_J,transmitted_J)>=0&&
    entries.every(row=>Object.values(row).every(x=>x>=0))
  return {profile,status:resolved?"balanced":"unresolved",scale_J,source,clock,window_s,incident_J,reflected_J,transmitted_J,deficit_J,
    initial_J,final_J,dissipated_J,incoherent_J,closure_J,layers:entries}
}
