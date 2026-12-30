"use strict"
const waves=require("./waves.cjs")
const c=299792458,Z=376.730313,tau=2*Math.PI
const mul=([x,y],[a,b])=>[x*a-y*b,x*b+y*a]
const corr=([x,y],[a,b])=>[x*a+y*b,y*a-x*b]
const real=([x,y],phase)=>x*Math.cos(phase)-y*Math.sin(phase)
const dot=(a,b)=>a.reduce(([x,y],u,i)=>{
  const [r,s]=corr(u,b[i])
  return [x+r,y+s]
},[0,0])
module.exports=function beat({source,clock,lines,n=1,dx_nm,dy_nm,z_nm=0,depth_nm,window_s,rectangle_nm:rect,phase_span_rad}){
  if(![source,clock].every(x=>typeof x==="string"&&x.trim())||!Array.isArray(lines)||
    lines.length<1||lines.length>64||!(Number.isFinite(depth_nm)&&depth_nm>0)||
    !Array.isArray(window_s)||window_s.length!==2||!window_s.every(Number.isFinite)||
    !(window_s[0]<window_s[1]))throw Error("Require labeled phase clock, lines, depth and shutter")
  const [start,end]=window_s,dt=end-start
  const h=lines[0].ex?.length,w=lines[0].ex?.[0]?.length
  if(!(h*w*lines.length**2<=2e5))throw Error("Reduce line or grid count")
  if(rect!==undefined&&(![rect?.center,rect?.size].every(p=>
    Array.isArray(p)&&p.length===2&&p.every(Number.isFinite))||
    (h*w*lines.length)**2>2e5))throw Error("Use bounded aperture with at most 200000 pairs")
  const seen=new Set()
  const modes=lines.map(({ex,ey,wavelength_nm:l,...other})=>{
    if(Object.keys(other).length||seen.has(l)||ex.length!==h||ex[0].length!==w)
      throw Error("Use distinct wavelengths and co-registered peak electric fields")
    seen.add(l)
    return {...waves.bins({n,ex,ey,wavelength_nm:l,dx_nm,dy_nm,z_nm,
      vector_flux:{field_unit_v_m:1}}),l}
  })
  const [sx,sy]=rect?rect.size:[w*dx_nm,h*dy_nm]
  const area=sx*sy*1e-18,volume=area*depth_nm*1e-9
  const face=(count,pitch,i)=>[0,-1,1].map(side=>
    waves.interval(count,pitch,rect.center[i],rect.size[i],side))
  const X=rect&&face(w,dx_nm,0),Y=rect&&face(h,dy_nm,1)
  if(phase_span_rad!==undefined&&modes.length!==2)throw Error("Phase interval requires two colors")
  let cosine=0,sine=0
  const side=[0,0,0,0]
  let lower=0,upper=0,before=0,after=0,scale=0,incoherent=0
  for(const a of modes)for(const b of modes){
    // exp(-i omega t). Keep difference frequencies and discard sums.
    const freq=tau*c*1e9*((a.l-b.l)/a.l)/b.l
    const mid=freq*(start/2+end/2),half=freq*dt/2
    if(!(Math.abs(mid)+Math.abs(half)<1e7))throw Error("Unresolved beat phase")
    const gate=dt*(half?Math.sin(half)/half:1)
    const dielectric=typeof n==="number"?n*n:1+n.terms.reduce((v,[B,C])=>
      v+B*(1+C/(a.l*b.l))/((1-C/a.l**2)*(1-C/b.l**2)),0)
    for(let j=0;j<a.bins.length;j++)for(let l=rect?0:j;l<(rect?b.bins.length:j+1);l++){
      const u=a.bins[j],v=b.bins[l]
      const tx=rect?X.map(f=>f[l%w][j%w]):[[1,0]]
      const ty=rect?Y.map(f=>f[Math.floor(l/w)][Math.floor(j/w)]):[[1,0]]
      const aperture=mul(tx[0],ty[0])
      const phase=(u.beta-v.beta)*depth_nm
      if(Math.abs(phase)>1e7)throw Error("Unresolved spatial phase")
      const [mean,exit]=waves.axial((u.decay+v.decay)*depth_nm,phase)
      function cross(d){
        const r=(d+1)%3,s=(d+2)%3
        const p=corr(u.E[r],v.H[s]),q=corr(u.E[s],v.H[r])
        return p.map((x,i)=>(x-q[i])/2)
      }
      const flux=mul(aperture,cross(2)).map(x=>area*x)
      if(rect){
        const fx=mul(mean,mul(ty[0],cross(0))),fy=mul(mean,mul(tx[0],cross(1)))
        for(let i=1;i<=2;i++){
          const signed=gate*(i===1?-1:1)*depth_nm*1e-18
          side[i-1]+=signed*sy*real(mul(tx[i],fx),mid)
          side[i+1]+=signed*sx*real(mul(ty[i],fy),mid)
        }
        scale+=dt*2*depth_nm*1e-18*(sy*Math.hypot(...fx)+sx*Math.hypot(...fy))
      }
      const e=dot(u.E,v.E),m=dot(u.H,v.H)
      const stored=mul(mul(aperture,mean),e.map((x,i)=>volume*(x*dielectric/Z+m[i]*Z)/(4*c)))
      const input=gate*real(flux,mid),output=gate*real(mul(flux,exit),mid)
      lower+=input
      upper+=output
      before+=real(stored,freq*start)
      after+=real(stored,freq*end)
      scale+=dt*Math.hypot(...flux)+2*Math.hypot(...stored)
      if(a===b)incoherent+=output
      else if(modes.length===2){
        cosine+=output
        const [x,y]=mul(flux,exit)
        sine+=(a===modes[0]?1:-1)*gate*(x*Math.sin(mid)+y*Math.cos(mid))
      }
    }
  }
  const side_outward_J=side.reduce((s,x)=>s+x,0)
  const closure=lower-upper-side_outward_J-(after-before)
  if(![closure,scale,incoherent].every(Number.isFinite))throw Error("Unresolved beat integral")
  const phase_scan=modes.length===2?require("./beatphase.cjs")(
    [incoherent,cosine,sine],phase_span_rad):undefined
  return {phase_scan,source,clock,window_s,area_m2:area,side_outward_J,
    ...(rect?{walls_J:{xmin:side[0],xmax:side[1],ymin:side[2],ymax:side[3]}}:{}),lower_forward_J:lower,upper_forward_J:upper,
    incoherent_upper_J:incoherent,initial_J:before,final_J:after,closure_J:closure,
    absolute_scale_J:scale,diagnostics:modes.map(m=>m.diagnostics)}
}
