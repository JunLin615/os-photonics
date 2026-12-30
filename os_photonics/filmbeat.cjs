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
function components(field,l,d,amplitude,sx,pol){
  const [n,k]=field.q
  const t=tau*d/l
  if(!(t*n<1e7&&Number.isFinite(t*k)))throw Error("Unresolved film phase")
  return [1,-1].map(sign=>{
    const E=mul(amplitude,sign>0?field.forward_left:field.backward_right)
    const inv=scale([n,-k],1/(n*n+k*k))
    const Y=pol==="s"?field.q:add(field.q,scale(inv,sx*sx))
    const H=scale(mul(E,Y),sign)
    const Ez=pol==="p"?scale(mul(E,inv),-sign*sx):[0,0]
    const Hz=pol==="s"?scale(E,sx):[0,0]
    return {E,H,Ez,Hz,sign,beta:n*t,decay:k*t}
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
  return {E:mul(z,u.E),H:mul(z,u.H),Ez:mul(z,u.Ez),Hz:mul(z,u.Hz)}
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
module.exports=input=>{
  const {strength_path,...base}=input
  const result=filmbeat(base)
  if(strength_path!==undefined){
    if(!strength_path||Object.keys(strength_path).some(k=>!["layer","probe_nm","reading"].includes(k)))
      throw Error("Use a zero-based layer and probe_nm for the strength path")
    result.strength_path=result.status==="balanced"?require("./oscpath.cjs")(
      strength_path.layer,strength_path.probe_nm,base.layers,base.lines,
      layers=>filmbeat({...base,layers})): {status:"unresolved"}
  }
  if(strength_path?.reading!==undefined&&result.strength_path.status==="model_segment"){
    const path=result.strength_path
    path.conditioned=require("./oscreading.cjs")(strength_path.reading,path.ends)
  }
  return result
}
function filmbeat({source,clock,window_s,incident_n=1,substrate_n=1,layers,lines,cells_per_layer=0,
  kx_rad_m,angle_deg:angle,aperture_x_nm:strip,polarization="s",...extra}){
  const fixed=angle!==undefined
  if(fixed){
    if(!Number.isFinite(angle)||Math.abs(angle)>=90||kx_rad_m!==undefined||
      !Array.isArray(strip)||strip.length!==2||!strip.every(Number.isFinite)||!positive(strip[1]-strip[0]))
      throw Error("Fixed-angle input needs a finite x strip and no shared kx")
  }else if(strip!==undefined)throw Error("Use a common angle for the x strip")
  else if(kx_rad_m===undefined)kx_rad_m=0
  const slope=fixed?incident_n*Math.sin(angle*Math.PI/180):0
  if(![source,clock].every(s=>typeof s==="string"&&s.trim())||
    (!fixed&&!Number.isFinite(kx_rad_m))||!["s","p"].includes(polarization)||
    !positive(incident_n)||!positive(substrate_n)||!Array.isArray(window_s)||window_s.length!==2||
    !window_s.every(Number.isFinite)||!positive(window_s[1]-window_s[0])||
    !Array.isArray(layers)||!layers.length||!Array.isArray(lines)||!lines.length||lines.length>64||
    !Number.isInteger(cells_per_layer)||cells_per_layer<0||cells_per_layer>256||
    lines.length**2*layers.length*(cells_per_layer+1)>1e5||
    Object.keys(extra).some(k=>k!=="task")||
    !layers.every(({n,thickness_nm})=>positive(thickness_nm)&&(positive(n)||n?.model==="lorentz"))||
    lines.length**2*layers.reduce((s,r)=>s+1+(r.n.terms?.length??0),0)>1e5)
    throw Error("Use a bounded plane-wave stack, phase clock, lines and shutter")
  const [start,end]=window_s,dt=end-start
  const seen=new Set()
  const modes=lines.map(({wavelength_nm:l,power_W:p,phase_rad,...rest})=>{
    if(!positive(p)||!Number.isFinite(phase_rad)||Math.abs(phase_rad)>1e7||seen.has(l)||Object.keys(rest).length)
      throw Error("Supply unique lines with positive watts and phase in radians")
    seen.add(l)
    const sx=fixed?slope:kx_rad_m*l*1e-9/tau
    if(!(Math.abs(sx)<Math.min(incident_n,substrate_n)))throw Error("Both exterior ports must propagate")
    const angle_deg=fixed?angle:Math.asin(sx/incident_n)*180/Math.PI
    const sol=film({wavelength_nm:l,layers,incident_n,substrate_n,polarization,angle_deg})
    function admittance(n){
      const q=Math.sqrt(n*n-sx*sx)
      return polarization==="s"?q:n*n/q
    }
    const Yin=admittance(incident_n),Yout=admittance(substrate_n)
    const A=scale(phase(phase_rad),Math.sqrt(p/Yin))
    return {l,A,Yin,Yout,angle_deg,R:mul(A,sol.r),T:mul(A,sol.t),
      loss_W:p*sol.A,fields:sol.fields.map((v,i)=>components(v,l,layers[i].thickness_nm,A,sx,polarization))}
  })
  let incident_J=0,reflected_J=0,transmitted_J=0,interference_J=0
  const entries=layers.map(()=>({initial_J:0,final_J:0,dissipated_J:0,side_outward_J:0}))
  let origin=0
  const depth=layers.map(({thickness_nm:d},i)=>{
    const faces=Array.from({length:cells_per_layer+1},(_,j)=>origin+d*j/(cells_per_layer||1))
    origin+=d
    if(cells_per_layer&&faces.some((x,j)=>!Number.isFinite(x)||(j&&x<=faces[j-1])))
      throw Error("Unresolved depth grid")
    return Array.from({length:cells_per_layer},(_,j)=>({layer:i,range_nm:faces.slice(j,j+2),
      initial_J:0,final_J:0,dissipated_J:0,side_outward_J:0,left_J:0,right_J:0}))
  })
  for(const a of modes)for(const b of modes){
    const freq=tau*c*1e9*((a.l-b.l)/a.l)/b.l
    const mid=freq*(start/2+end/2),half=freq*dt/2
    if(!(Math.abs(mid)+Math.abs(half)<1e7))throw Error("Unresolved shutter phase")
    const dk=-freq*slope/c
    const xmid=fixed?dk*1e-9*(strip[0]/2+strip[1]/2):0
    const xhalf=fixed?dk*1e-9*(strip[1]-strip[0])/2:0
    if(!(Math.abs(xmid)+Math.abs(xhalf)<1e7))throw Error("Unresolved aperture phase")
    const aperture=scale(phase(xmid),xhalf?Math.sin(xhalf)/xhalf:1)
    const gate=scale(mul(aperture,phase(mid)),dt*(half?Math.sin(half)/half:1))
    for(const key of ["A","R","T"]){
      const v=mul(gate,corr(a[key],b[key]))[0]*(key==="T"?b.Yout:b.Yin)
      if(key==="A")incident_J+=v
      if(key==="R")reflected_J+=v
      if(key==="T")transmitted_J+=v
    }
    // The incident and reflected modes have unequal admittances
    // between colors. Cross terms survive a partial beat window.
    interference_J+=(b.Yin-a.Yin)*mul(gate,corr(a.R,b.A))[0]
    for(const [i,{n,thickness_nm:d}] of layers.entries()){
      const [electric,friction]=oscillator(n,a.l,b.l)
      const s=d*1e-9/c
      function integrate(row,A,B,s){
        let e=[0,0],h=[0,0],side=[0,0]
        for(const u of A)for(const v of B){
          const avg=overlap(u,v)
          if(dk!==0)side=add(side,mul(avg,polarization==="s"?
            corr(u.E,v.Hz):scale(corr(u.Ez,v.H),-1)))
          e=add(e,mul(avg,add(corr(u.E,v.E),corr(u.Ez,v.Ez))))
          h=add(h,mul(avg,add(corr(u.H,v.H),corr(u.Hz,v.Hz))))
        }
        // Difference of the wall phases / width = i dk times
        // the same aperture average used for the normal flux.
        row.side_outward_J-=dk*s*c*mul(gate,side)[1]
        const stored=scale(mul(aperture,add(mul(e,electric),h)),s/2)
        row.initial_J+=mul(stored,phase(freq*start))[0]
        row.final_J+=mul(stored,phase(freq*end))[0]
        row.dissipated_J+=s*mul(gate,mul(e,friction))[0]
      }
      const A=a.fields[i],B=b.fields[i]
      integrate(entries[i],A,B,s)
      function flux(x){
        return mul(gate,corr(at(A,x).E,at(B,x).H))[0]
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
  const deficit_J=incident_J+interference_J-reflected_J-transmitted_J
  const side_outward_J=sum("side_outward_J")
  const closure_J=deficit_J-side_outward_J-dissipated_J-(final_J-initial_J)
  const incoherent_J=dt*modes.reduce((s,m)=>s+m.loss_W,0)
  if(![closure_J,incoherent_J].every(Number.isFinite))throw Error("Nonfinite power balance")
  const scale_J=Math.abs(incident_J)+Math.abs(reflected_J)+Math.abs(transmitted_J)+Math.abs(interference_J)+initial_J+final_J+incoherent_J
  let profile
  if(cells_per_layer){
    const cells=depth.flat()
    let worst=0,left=incident_J+interference_J-reflected_J,total=0
    for(const row of cells){
      row.closure_J=row.left_J-row.right_J-row.side_outward_J-row.dissipated_J-(row.final_J-row.initial_J)
      worst=Math.max(worst,Math.abs(left-row.left_J),Math.abs(row.closure_J))
      total+=row.dissipated_J
      left=row.right_J
    }
    worst=Math.max(worst,Math.abs(left-transmitted_J),Math.abs(total-dissipated_J))
    profile={cells,max_error_J:worst}
  }
  const resolved=(!profile||(profile.max_error_J<=1e-9*scale_J&&profile.cells.every(
    r=>r.initial_J>=0&&r.final_J>=0&&r.dissipated_J>=0)))&&Number.isFinite(scale_J)&&scale_J>0&&Math.abs(closure_J)<=1e-9*scale_J&&
    entries.every(row=>row.initial_J>=0&&row.final_J>=0&&row.dissipated_J>=0)
  return {profile,status:resolved?"balanced":"unresolved",scale_J,source,clock,window_s,polarization,kx_rad_m,
    aperture_x_nm:strip,side_outward_J,angles_deg:modes.map(m=>m.angle_deg),interference_J,incident_J,reflected_J,transmitted_J,deficit_J,
    initial_J,final_J,dissipated_J,incoherent_J,closure_J,layers:entries}
}
