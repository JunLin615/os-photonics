'use strict'

// Normal incidence from vacuum. U is Ey (s) or Z0 Hy (p).
// V and W are the z and x face fields, staggered half a step.
const pi = Math.PI, Z0 = 376.730313668
const check = (ok,message)=>{ if (!ok) throw new RangeError(message) }
const array = n=>new Float64Array(n)
const abs2 = ([x,y])=>x*x+y*y
const pair = n=>[array(n),array(n)]
function coefficient([a,b],[c,d],phase,factor) {
  const f = factor/(c*c+d*d)
  const x = (a*c+b*d)*f, y = (b*c-a*d)*f
  return [x*Math.cos(phase)+y*Math.sin(phase),y*Math.cos(phase)-x*Math.sin(phase)]
}
function changes(a,b) {
  const delta = (u,v)=>Math.hypot(u[0]-v[0],u[1]-v[1])
  const orders = a.orders.map((o,i)=>{
    const p=b.orders[i]
    check(p && p.m===o.m,'Grid changes the set of propagating orders')
    return {m:o.m,r:delta(o.r,p.r),t:delta(o.t,p.t),R:Math.abs(o.R-p.R),T:Math.abs(o.T-p.T)}
  })
  const R=Math.abs(a.R-b.R), T=Math.abs(a.T-b.T), A=Math.abs(a.A-b.A)
  const result={R,T,A,orders,max_change:Math.max(R,T,A,...orders.flatMap(p=>[p.r,p.t,p.R,p.T]))}
  if (a.layer_absorption && b.layer_absorption) {
    result.layer_absorption=a.layer_absorption.map((v,i)=>Math.abs(v-b.layer_absorption[i]))
    for (const delta of result.layer_absorption) result.max_change=Math.max(result.max_change,delta)
  }
  return result
}

function grid(model,h) {
  const {wavelength_nm:w,period_nm:P,thickness_nm:d,profiles,layered,polarization,cycles,courant:S,extra_pad}=model
  const tm = polarization==='p'
  const N=Math.round(P/h), D=Math.round(d/h)
  const dt=S*h/w, steps=Math.ceil(cycles/dt), cut=Math.floor(0.8*steps)
  const pad=Math.ceil(steps/2)+2+extra_pad
  const src=pad, left=src+4, first=left+5, right=first+D+4, end=right+pad
  const echo=Math.min(src+left,2*end-src-right)
  check(echo>steps,'Boundary can reach a monitor')
  check(N>=4 && D>=1 && steps>=80 && steps<=4096 && N*(end+1)*steps<=8e7,
    'Grid outside the 80 million space-time cell budget')
  const L=(end+1)*N
  const U=array(L), V=array(L), W=array(L)
  const eps=array(L).fill(1), sigma=array(L)
  const xplus=array(N), xminus=array(N)
  for (let x=0;x<N;x++) {
    xplus[x]=x===N-1 ? 1-N : 1
    xminus[x]=x===0 ? N-1 : -1
  }
  const layer=[]
  let z0=first
  for (const [l,profile] of profiles.entries()) {
    const z1=z0+Math.round(profile.thickness_nm/h)
    for (let z=z0;z<z1;z++) {
      layer[z-first]=l
      for (let x=0;x<N;x++) {
        const material=profile.at(x,N), i=z*N+x
        eps[i]=material.n**2
        sigma[i]=Z0*material.sigma_S_m*h*1e-9
      }
    }
    z0=z1
  }
  // Average tangential electric material values on a shared face.
  const off=(first-1)*N, cells=(D+1)*N
  function electric(next) {
    const update=array(L).fill(S), damp=array(L).fill(1), loss=[]
    for (let i=off;i<off+cells;i++) {
      const j=next(i)
      const e=(eps[i]+eps[j])/2, g=(sigma[i]+sigma[j])/2
      const b=S*g/2
      update[i]=S/(e+b)
      damp[i]=(e-b)/(e+b)
      if (g) loss.push({i,j,g,re:0,im:0})
    }
    return {update,damp,loss}
  }
  const eu=tm ? null : electric(i=>i)
  const ev=tm ? electric(i=>i+N) : null
  const ew=tm ? electric(i=>i+xplus[i%N]) : null
  const incident=[0,0], front=pair(N), back=pair(N)
  const E0=array(end+1), H0=array(end+1)
  const k=Math.sin(pi*dt)/S, k0=2*Math.asin(k)
  function spectrum() {
    check(abs2(incident)>1e-14,'Insufficient incident spectrum')
    const orders=[]
    let R=0,T=0,discrete_out=0
    for (let m=-Math.floor(N/2);m<=Math.floor((N-1)/2);m++) {
      const sx=m*w/P, a=1-sx*sx, b=k*k-Math.sin(pi*m/N)**2
      check(Math.abs(a)>1e-9 && Math.abs(b)>1e-12 && (a>0)===(b>0),
        'Grazing or lattice-shifted cutoff, change wavelength or refine')
      if (a<0) continue
      const q=Math.sqrt(a), kz=2*Math.asin(Math.sqrt(b))
      function project(f) {
        let re=0, im=0
        for (let x=0;x<N;x++) {
          const phase=2*pi*m*((x+0.5)/N-0.5)
          const c=Math.cos(phase), s=Math.sin(phase)
          re+=f[0][x]*c+f[1][x]*s
          im+=f[1][x]*c-f[0][x]*s
        }
        return coefficient([re/N,im/N],incident,4.5*(kz+k0),1)
      }
      const u=project(front), v=project(back)
      const r=u.map(x=>x*(tm ? -q : 1)), t=v.map(x=>x*(tm ? q : 1))
      const reflected=q*abs2(u), transmitted=q*abs2(v)
      R+=reflected
      T+=transmitted
      discrete_out+=Math.sin(kz)/Math.sin(k0)*(abs2(u)+abs2(v))
      orders.push({m,kx_over_k0:sx,q,r,t,R:reflected,T:transmitted})
    }
    const layers=profiles.map(()=>0)
    let loss=0
    for (const e of tm ? [ev,ew] : [eu])
      for (const p of e.loss) {
        const norm=p.re*p.re+p.im*p.im
        loss+=p.g*norm
        // Each adjacent cell supplies its own half of the face conductance.
        for (const i of [p.i,p.j])
          if (sigma[i]) layers[layer[Math.floor(i/N)-first]]+=sigma[i]*norm/2
      }
    const A=loss/(N*abs2(incident))
    const discrete_A=A*Math.cos(pi*dt)/Math.cos(k0/2)
    check([A,R,T,discrete_out].every(Number.isFinite),'Unresolved spectrum')
    const detail=layered ? {layer_absorption:layers.map(x=>x/(N*abs2(incident)))} : {}
    return {...detail,orders,R,T,A,balance_error:1-R-T-A,discrete_A,
      discrete_balance_error:1-discrete_out-discrete_A}
  }
  let short,peak=0,tail=0
  for (let j=0;j<steps;j++) {
    const t=(j+1)*dt, phase=2*pi*t
    const c=Math.cos(phase), s=Math.sin(phase)
    const pulse=Math.exp(-0.5*((t-5)/0.7)**2)*c
    for (let z=0;z<end;z++) H0[z]+=S*(E0[z]-E0[z+1])
    for (let z=1;z<end;z++) E0[z]+=S*(H0[z-1]-H0[z])
    E0[src]+=pulse
    // Outside the causal diamond fields are either zero or can no
    // longer reach any monitor during this record.
    const lo=Math.max(0,src-j-1,left-(steps-j)-2)
    const hi=Math.min(end,src+j+2,right+(steps-j)+2)
    for (let z=lo;z<hi;z++) {
      const base=z*N
      for (let x=0;x<N;x++) {
        const i=base+x
        const dz=U[i]-U[i+N], dx=U[i]-U[i+xplus[x]]
        if (tm) {
          V[i]=ev.damp[i]*V[i]+ev.update[i]*dz
          W[i]=ew.damp[i]*W[i]+ew.update[i]*dx
        } else {
          V[i]+=S*dz
          W[i]+=S*dx
        }
      }
    }
    for (let z=lo+1;z<hi;z++) {
      const base=z*N
      for (let x=0;x<N;x++) {
        const i=base+x
        const curl=V[i-N]-V[i]+W[i+xminus[x]]-W[i]
        U[i]=tm ? U[i]+S*curl : eu.damp[i]*U[i]+eu.update[i]*curl
      }
    }
    for (let x=0;x<N;x++) U[src*N+x]+=pulse
    function accumulate(e,field) {
      for (const p of e.loss) {
        p.re+=field[p.i]*c
        p.im+=field[p.i]*s
      }
    }
    // The half-step time phase cancels in the squared norms for loss.
    if (tm) { accumulate(ev,V); accumulate(ew,W) }
    else accumulate(eu,U)
    incident[0]+=c*E0[left]
    incident[1]+=s*E0[left]
    let amp=Math.abs(E0[left])
    for (let x=0;x<N;x++) {
      const r=U[left*N+x]-E0[left], v=U[right*N+x]
      front[0][x]+=r*c
      front[1][x]+=r*s
      back[0][x]+=v*c
      back[1][x]+=v*s
      amp=Math.max(amp,Math.abs(r),Math.abs(v))
    }
    peak=Math.max(peak,amp)
    if (j>=cut) tail=Math.max(tail,amp)
    if (j+1===cut) short=spectrum()
  }
  const full=spectrum()
  return {...full,spacing_nm:h,period_cells:N,depth_cells:D,
    dt_fs:S*h/299.792458,steps,short_steps:cut,earliest_boundary_step:echo,
    z_monitors_nm:[-4.5*h,d+4.5*h],window_change:changes(full,short),tail_relative:tail/peak}
}

module.exports = function yee2d(request) {
  const {wavelength_nm,period_nm,spacing_nm,layers,polarization,cycles=16,courant=0.68,
  harmonic_check=false,extra_pad=0,tolerance=0.01,angle_deg=0,incident_n=1,substrate_n=1}=request
  check([wavelength_nm,period_nm,spacing_nm,tolerance,courant]
    .every(v=>Number.isFinite(v) && v>0),'Require positive finite dimensions and controls')
  check(['s','p'].includes(polarization) && angle_deg===0 && incident_n===1 && substrate_n===1,
    'Normal incidence between vacuum ports only')
  check(Number.isInteger(extra_pad) && extra_pad>=0 && Number.isFinite(cycles) && cycles>=12 &&
    cycles<=128 && courant<=1/Math.SQRT2,'Invalid geometry, time window or 2D Courant number')
  function material({n,sigma_S_m=0}) {
    check(Number.isFinite(n) && n>=1 && Number.isFinite(sigma_S_m) && sigma_S_m>=0,
      'Expected real dielectric index >=1 and nonnegative conductivity')
    const im=Z0*sigma_S_m*wavelength_nm*1e-9/(2*pi)
    const a=Math.sqrt((n*n+Math.hypot(n*n,im))/2)
    const index=[a,im/(2*a)]
    check(wavelength_nm>=8*spacing_nm*Math.hypot(...index),'Resolve shortest wavelength')
    return {n,sigma_S_m,index}
  }
  const layered=layers!==undefined
  check(!layered || (Array.isArray(layers) && layers.length &&
    ['thickness_nm','shift_nm','fill','ridge','groove','segments'].every(k=>request[k]===undefined)),
    'Choose either layers or one flat profile')
  const cells=x=>{
    const i=Math.round(x/spacing_nm)
    check(Number.isSafeInteger(i) && Math.abs(i-x/spacing_nm)<1e-9,'Align geometry to the grid')
    return i
  }
  const count=cells(period_nm)
  check(count>=4,'Require at least four cells per period')
  let depth=0, transit_cycles=0
  const profiles=(layers??[request]).map(({thickness_nm:t,shift_nm=0,segments,fill,ridge,groove})=>{
    check(Number.isFinite(t) && cells(t)>0 && Number.isFinite(shift_nm),'Invalid layer geometry')
    depth+=cells(t)
    let at,index,slow
    if (segments!==undefined) {
      check(layered && Array.isArray(segments) && segments.length &&
        [fill,ridge,groove].every(x=>x===undefined),'Use either segments or binary geometry per layer')
      const shift=cells(shift_nm)%count
      let end=0
      slow=0
      const intervals=segments.map(pair=>{
        check(Array.isArray(pair) && pair.length===2 && Number.isFinite(pair[0]) &&
          cells(pair[0])>0,'Expected positive segment width and material')
        end+=cells(pair[0])
        const m=material(pair[1])
        slow=Math.max(slow,m.n)
        return {end,m}
      })
      check(end===count,'Segments must span one period')
      at=(x,N)=>{
        const u=(x/(N/count)-shift+count)%count
        return intervals.find(v=>u<v.end).m
      }
      index={segments:segments.map(([w],i)=>[w,intervals[i].m.index])}
    } else {
      check(Number.isFinite(fill) && fill>=0 && fill<=1,'Invalid fill')
      const a=material(ridge), b=material(groove)
      const width=cells(fill*period_nm)
      const start=width===0 || width===count ? 0 : cells((count-width)*spacing_nm/2+shift_nm)%count
      at=(x,N)=>(x/(N/count)-start+count)%count<width ? a : b
      slow=Math.max(a.n,b.n)
      index={fill,ridge_n:a.index,groove_n:b.index}
    }
    transit_cycles+=t*slow/wavelength_nm
    return {thickness_nm:t,at,index:{thickness_nm:t,shift_nm,...index}}
  })
  const thickness_nm=depth*spacing_nm
  const model={wavelength_nm,period_nm,thickness_nm,profiles,layered,polarization,cycles,courant,extra_pad}
  check(typeof harmonic_check==='boolean','Expected boolean harmonic_check')
  const coarse=grid(model,spacing_nm), fine=grid(model,spacing_nm/2)
  const grid_change=changes(fine,coarse), reasons=[]
  if (5+transit_cycles+3>0.8*cycles) reasons.push('short_transit_window')
  if (grid_change.max_change>tolerance) reasons.push('grid')
  for (const [name,g] of [['coarse',coarse],['fine',fine]]) {
    if (g.tail_relative>tolerance || g.window_change.max_change>tolerance) reasons.push(name+'_window')
    if (Math.max(Math.abs(g.balance_error),Math.abs(g.discrete_balance_error))>tolerance)
      reasons.push(name+'_balance')
  }
  let harmonic
  if (harmonic_check) {
    const solve=require('./harmonic.cjs')
    const lattice=solve(model,spacing_nm/2,courant)
    const continuous_time=solve(model,spacing_nm/2,0)
    const spatial_coarse=solve(model,spacing_nm,0)
    const diagnostics={
      finite_window:changes(fine,lattice),
      time_step:changes(lattice,continuous_time),
      space:changes(continuous_time,spatial_coarse)
    }
    for (const [name,d] of Object.entries(diagnostics))
      if (d.max_change>tolerance) reasons.push(name)
    if ([lattice,continuous_time,spatial_coarse].some(g=>
        Math.max(Math.abs(g.discrete_balance_error),Math.abs(g.balance_error))>tolerance))
      reasons.push('harmonic_balance')
    harmonic={lattice,continuous_time,spatial_coarse,...diagnostics}
  }
  const equivalent_device={wavelength_nm,period_nm,
    ...(layered ? {layers:profiles.map(p=>p.index)} : profiles[0].index)}
  return {harmonic,polarization,transit_cycles,equivalent_device,coarse,fine,grid_change,reasons,tolerance,
    status:reasons.length ? 'unresolved' : 'within_limits'}
}
