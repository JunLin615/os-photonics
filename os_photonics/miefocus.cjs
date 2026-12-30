'use strict'
const mie=require('./mie.cjs')
const quadrature=require('./voxeliter.cjs').quadrature
const tau=2*Math.PI

// m=0 vector harmonics reduce to one normalized associated Legendre
// function. A meridional pupil excites electric multipoles, an azimuthal
// pupil magnetic ones. The sharp pupil edge stays in the direct field.
module.exports=function miefocus({wavelength_nm,radius_nm,n,background_n=1,source,power_W,
  na,inner_na=0,detector,basis='radial',max_order,nodes=32,matched=false,axial_bracket_nm,axial_scan_nm,interior_nodes}) {
  if (!(typeof matched==='boolean'&&typeof source==='string'&&source.trim()&&Number.isFinite(power_W)&&power_W>0&&
    Number.isFinite(na)&&na>0&&na<=background_n&&Number.isFinite(inner_na)&&inner_na>=0&&inner_na<na&&['radial','azimuthal'].includes(basis)&&
    Number.isInteger(nodes)&&nodes>=4&&nodes<=192)) throw Error('Invalid focused sphere')
  const {terms,estimated_order}=mie({wavelength_nm,radius_nm,n,background_n,max_order,angles_deg:[]})
  const start=Math.asin(inner_na/background_n),end=Math.asin(na/background_n)
  const omega=2*tau*Math.sin((end+start)/2)*Math.sin((end-start)/2)
  if(!(omega>0&&Number.isFinite(1/omega)))throw Error('unresolved pupil width')
  const norm=1/Math.sqrt(omega)
  const scan=axial_scan_nm!==undefined
  if(axial_bracket_nm!==undefined&&background_n!==1)throw Error('vacuum bracket only')
  if(scan&&!(background_n===1&&Array.isArray(axial_scan_nm)&&axial_scan_nm.length>0&&
    axial_scan_nm.length<=64&&axial_scan_nm.every(z=>Number.isFinite(z)&&Math.abs(z/wavelength_nm)<=20)))
    throw Error('axial scan requires vacuum and 1 to 64 positions within 20 wavelengths')
  const orders=scan?[...terms,{l:terms.length+1}]:terms
  function at(theta) {
    let prev=0,p=1
    return orders.map(({l})=>{
      const value=Math.sin(theta)*p*Math.sqrt((2*l+1)/(2*tau*l*(l+1)))
      const next=((2*l+1)*Math.cos(theta)*p-(l+1)*prev)/l
      prev=p
      p=next
      return value
    })
  }
  const q=quadrature(nodes)
  function zone(a,b) {
    return q.map(({mu,weight})=>{
      const theta=a+(mu+1)*(b-a)/2
      return {cosine:Math.cos(theta),functions:at(theta),solid:tau*weight*(b-a)/2*Math.sin(theta)}
    })
  }
  const pupil=zone(start,end),hole=start?zone(0,start):[]
  let scattered_W=0,absorbed_W=0,extinction_W=0
  const modes=terms.map((term,j)=>{
    const coefficient=pupil.reduce((s,v)=>s+v.functions[j]*v.solid*norm,0)
    const electric=basis==='radial'
    const [x,y]=electric?term.a:term.b
    const loss=electric?term.electric_loss:term.magnetic_loss
    const weight=4*power_W*coefficient**2
    const scattering=weight*(x*x+y*y),absorption=weight*loss
    scattered_W+=scattering
    absorbed_W+=absorption
    extinction_W+=weight*x
    return {l:term.l,coefficient,scattered:[-2*coefficient*x,-2*coefficient*y],
      scattering_W:scattering,absorption_W:absorption}
  })
  function power(region,initial) {
    return power_W*region.reduce((s,{functions,solid})=>{
      let x=initial,y=0
      for(let j=0;j<modes.length;j++) {
        x+=functions[j]*modes[j].scattered[0]
        y+=functions[j]*modes[j].scattered[1]
      }
      return s+solid*(x*x+y*y)
    },0)
  }
  const reflected_W=power(zone(Math.PI/2,Math.PI),0)
  const collected_W=power(pupil,norm)
  const central_W=power(hole,0)
  const transmitted_W=collected_W+central_W+power(zone(end,Math.PI/2),0)
  let inside
  if(interior_nodes!==undefined) {
    inside=interior({wavelength_nm,radius_nm,n,background_n,power_W,basis,modes,count:interior_nodes})
    inside.error_W=inside.total_W-absorbed_W
  }
  let reception
  if(matched){
    const projection=reverse=>[0,1].map(j=>modes.reduce((s,m)=>{
      const sign=reverse?(-1)**(m.l+(basis==='radial'?1:0)):1
      return s+sign*m.coefficient*m.scattered[j]
    },0))
    reception=require('./focusMode.cjs')(power_W,extinction_W,projection(false),projection(true))
  }
  // Sum outgoing intensity over a detector annulus. Resolve both edges
  // of the direct beam before integrating the interference term.
  let collect
  if(detector!==undefined){
    const {side,na:outer,inner_na:inner=0}=detector??{}
    if(!(['forward','backward'].includes(side)&&Number.isFinite(outer)&&
      Number.isFinite(inner)&&inner>=0&&inner<outer&&outer<=background_n&&
      Object.keys(detector).every(x=>['side','na','inner_na'].includes(x))))
      throw Error('Invalid angular detector')
    const a=Math.asin(inner/background_n),b=Math.asin(outer/background_n)
    const edges=side==='forward'?[a,...[start,end].filter(t=>a<t&&t<b),b]:
      [Math.PI-b,Math.PI-a]
    const segments=edges.slice(1).map((right,i)=>{
      const left=edges[i]
      return {lit:side==='forward'&&left>=start&&right<=end,nodes:zone(left,right)}
    })
    collect=(scattered,z)=>{
      let direct=0,scatteredPower=0,cross=0,total=0
      for(const segment of segments)for(const v of segment.nodes){
        const phase=tau*z*v.cosine/wavelength_nm
        const u=segment.lit?norm*Math.cos(phase):0,w=segment.lit?norm*Math.sin(phase):0
        let x=0,y=0
        for(let j=0;j<scattered.length;j++){
          x+=v.functions[j]*scattered[j][0]
          y+=v.functions[j]*scattered[j][1]
        }
        direct+=v.solid*(u*u+w*w)
        scatteredPower+=v.solid*(x*x+y*y)
        cross+=2*v.solid*(u*x+w*y)
        total+=v.solid*((x+u)**2+(y+w)**2)
      }
      return {side,na:outer,inner_na:inner,direct_W:power_W*direct,
        scattered_W:power_W*scatteredPower,interference_W:power_W*cross,power_W:power_W*total}
    }
  }
  let axial
  if(scan) {
    if(interior_nodes!==undefined&&axial_scan_nm.length*interior_nodes**2>8192)
      throw Error("reduce positions or interior nodes to at most 8192 scan rings")
    const rest=hole.concat(zone(end,Math.PI))
    const re=([x,y],[a,b])=>x*a+y*b
    // Multiplication by cos(theta) connects only adjacent m=0 orders.
    const link=l=>Math.sqrt(l*(l+2)/((2*l+1)*(2*l+3)))
    axial=axial_scan_nm.map(z_nm=>{
      const beam=pupil.map(({cosine})=>{
        const phase=tau*(z_nm/wavelength_nm)*cosine
        return [norm*Math.cos(phase),norm*Math.sin(phase)]
      })
      const C=orders.map((_,l)=>pupil.reduce((sum,v,i)=>
        add(sum,scale(beam[i],v.solid*v.functions[l])),[0,0]))
      let absorbed=0,removed=0,recoil=0
      const scattered=terms.map((m,i)=>{
        const electric=basis==='radial'
        absorbed+=4*norm2(C[i])*(electric?m.electric_loss:m.magnetic_loss)
        const f=scale(mul(C[i],electric?m.a:m.b),-2)
        const moment=add(scale(C[i+1],link(i+1)),i?scale(C[i-1],link(i)):[0,0])
        removed-=2*re(moment,f)
        return f
      })
      for(let i=1;i<scattered.length;i++)recoil+=2*link(i)*re(scattered[i-1],scattered[i])
      let balance=absorbed,direct=0
      for(const region of [pupil,rest])region.forEach((v,i)=>{
        const f=scattered.reduce((sum,b,j)=>add(sum,scale(b,v.functions[j])),[0,0])
        const change=v.solid*(norm2(f)+(region===pupil?2*re(beam[i],f):0))
        balance+=change
        direct-=v.cosine*change
      })
      const unit=power_W/299792458
      const extra=collect?{detector:collect(scattered,z_nm)}:{}
      if(matched){
        const overlap=reverse=>scattered.reduce((sum,b,i)=>{
          const [x,y]=C[i]
          const sign=reverse?(-1)**(i+(basis==='radial'?0:1)):1
          return add(sum,scale(mul([x,reverse?y:-y],b),sign))
        },[0,0])
        const forward=overlap(false)
        const extinction=scattered.reduce((s,b,i)=>s-2*re(C[i],b),0)
        extra.matched=require('./focusMode.cjs')(power_W,power_W*extinction,forward,overlap(true))
      }
      if(interior_nodes!==undefined){
        extra.inside=interior({wavelength_nm,radius_nm,n,background_n,power_W,basis,
          modes:modes.map(({l},i)=>({l,coefficient:C[i]})),count:interior_nodes})
        extra.inside.error_W=extra.inside.total_W-absorbed*power_W
      }
      return {...extra,z_nm,absorbed_W:power_W*absorbed,extinction_first_W:power_W*removed,
        scattering_first_W:power_W*recoil,force_N:unit*(removed-recoil),
        angular_force_N:unit*direct,balance_error_W:balance*power_W}
    })
  }
  const root=axial_bracket_nm===undefined?null:bracket(axial_bracket_nm,pupil,norm,terms,basis,wavelength_nm,power_W,end-start,radius_nm,n)
  return {...(collect?{detector:collect(modes.map(m=>m.scattered),0)}:{}),...(root?{axial_bracket:root}:{}),...(scan?{axial}:{}),...(matched?{matched:reception}:{}),...(inside?{inside}:{}),source,basis,power_W,nodes,estimated_order,max_order:terms.length,modes,
    inner_na,central_W,reflected_W,collected_W,transmitted_W,scattered_W,absorbed_W,extinction_W,
    balance_error_W:power_W-transmitted_W-reflected_W-absorbed_W,
    modal_error_W:extinction_W-scattered_W-absorbed_W}
}

// Regular spherical Bessel functions j_l(z) and (z j_l)'/z by a
// convergent series, restricted to small/moderate internal argument.
const add=([a,b],[c,d])=>[a+c,b+d]
const mul=([a,b],[c,d])=>[a*c-b*d,b*c+a*d]
const scale=([a,b],s)=>[a*s,b*s]
const norm2=([a,b])=>a*a+b*b
function regular(z,l) {
  let term=[1/3,0]
  for(let j=2;j<=l;j++) term=scale(mul(term,z),1/(2*j+1))
  let ratio=term,tangent=scale(term,l+1)
  const z2=mul(z,z)
  for(let j=1;j<=40;j++) {
    term=scale(mul(z2,term),-1/(2*j*(2*l+2*j+1)))
    ratio=add(ratio,term)
    tangent=add(tangent,scale(term,l+1+2*j))
  }
  return {ratio,tangent,j:mul(ratio,z)}
}
function interior({wavelength_nm,radius_nm:R,n,background_n:bg,power_W,basis,modes,count}) {
  const lambda=wavelength_nm/bg,x=tau*R/lambda
  const m=scale(Array.isArray(n)?n:[n,0],1/bg)
  const z=scale(m,x),electric=basis==='radial'
  if(!(x<=8&&Math.hypot(...z)<=8&&Number.isInteger(count)&&count>=2&&count<=64))
    throw Error('Interior requires size parameters <=8, interior_nodes 2..64')
  const {psi,chi}=mie.external(x,modes.length)
  const xi=l=>[psi[l],-chi[l]]
  const weights=modes.map(({coefficient,l})=>{
    const {j,tangent}=regular(z,l)
    const P=mul(z,j),D=mul(z,tangent)
    const dxi=add(xi(l-1),scale(xi(l),-l/x))
    const den=add(mul(electric?mul(m,P):P,dxi),scale(mul(electric?D:mul(m,D),xi(l)),-1))
    const c=scale(mul(m,[den[1],den[0]]),1/norm2(den))
    const phase=[[1,0],[0,1],[-1,0],[0,-1]][(electric?l-1:l)%4]
    const basisWeight=mul(phase,c)
    return Array.isArray(coefficient)?scale(mul(basisWeight,coefficient),2*tau):
      scale(basisWeight,2*tau*coefficient)
  })
  const factor=power_W/lambda**2*(2*tau/lambda)*m[0]*m[1]
  const q=quadrature(count),rings=[]
  let total_W=0,first=0,second=0
  for(const {mu:u,weight:wr} of q) {
    const r=R*(u+1)/2
    const functions=modes.map(({l})=>regular(scale(z,r/R),l))
    for(const {mu,weight} of q) {
      const s=Math.sqrt(1-mu*mu)
      let Y=1,prev=0,p=1,last=0,Er=[0,0],Et=[0,0]
      for(let i=0;i<modes.length;i++) {
        const l=i+1,L=l*(l+1),a=Math.sqrt((2*l+1)/(2*tau))
        const next=((2*l-1)*mu*Y-(l-1)*prev)/l
        prev=Y
        Y=next
        const {j,ratio,tangent}=functions[i]
        if(electric) Er=add(Er,scale(mul(weights[i],ratio),-a*Math.sqrt(L)*Y))
        Et=add(Et,scale(mul(weights[i],electric?tangent:j),a*s*p/Math.sqrt(L)))
        const derivative=((2*l+1)*mu*p-(l+1)*last)/l
        last=p
        p=derivative
      }
      const density=factor*(norm2(Er)+norm2(Et))
      const volume_nm3=tau*r*r*R/2*wr*weight
      const watts=density*volume_nm3
      total_W+=watts
      first+=watts*r*mu
      second+=watts*(r*s)**2
      rings.push({rho_nm:r*s,z_nm:r*mu,volume_nm3,density_W_m3:density*1e27,watts})
    }
  }
  if(!Number.isFinite(total_W)) throw Error('Unresolved internal field')
  return {rings,total_W,centroid_z_nm:total_W?first/total_W:null,
    rms_rho_nm:total_W?Math.sqrt(second/total_W):null}
}

// Expand F(z) in phase differences of discrete pupil directions. This
// certification only concerns interpolation within that fixed model.
function bracket(interval,pupil,norm,terms,basis,wavelength,power,end,radius,n) {
  if(!Array.isArray(interval)||interval.length!==2||!interval.every(z=>
    Number.isFinite(z)&&Math.abs(z/wavelength)<=20)||interval[0]>=interval[1]||
    pupil.length**2*terms.length>1e6)throw Error('invalid axial bracket or excessive modal pairs')
  const C=pupil.map(v=>terms.map((_,i)=>norm*v.solid*v.functions[i]))
  const S=C.map(row=>row.map((x,i)=>scale(basis==='radial'?terms[i].a:terms[i].b,-2*x)))
  const link=terms.map(({l})=>Math.sqrt(l*(l+2)/((2*l+1)*(2*l+3))))
  const conj=([x,y])=>[x,-y]
  function kernel(i,j){
    let value=[0,0]
    for(let l=0;l<terms.length;l++){
      value=add(value,scale(S[j][l],C[i][l]*pupil[i].cosine))
      if(l+1<terms.length)value=add(value,scale(mul(conj(S[i][l]),S[j][l+1]),link[l]))
    }
    return scale(value,-2*power/299792458)
  }
  const pairs=[]
  let curvature=0,dc=0,amplitude=0
  for(let i=0;i<C.length;i++){
    const diagonal=kernel(i,i)[0]
    dc+=diagonal
    amplitude+=Math.abs(diagonal)
    for(let j=0;j<i;j++){
      const [x,y]=add(kernel(i,j),conj(kernel(j,i)))
      const w=tau/wavelength*(pupil[j].cosine-pupil[i].cosine)
      curvature+=Math.hypot(x,y)*w*w
      amplitude+=Math.hypot(x,y)
      pairs.push([x,y,w])
    }
  }
  const at=z=>{
    let force=dc,slope=0
    for(const [x,y,w] of pairs){
      const c=Math.cos(w*z),s=Math.sin(w*z)
      force+=x*c-y*s
      slope-=w*(x*s+y*c)
    }
    return {force,slope}
  }
  let [lo,hi]=interval
  const ends=[at(lo).force,at(hi).force]
  const guard=1e-11*amplitude
  const result={range_nm:interval,endpoint_N:ends,curvature_N_nm2:curvature,
    force_guard_N:guard,status:'unresolved'}
  if(![...ends,guard,curvature].every(Number.isFinite))throw Error('nonfinite bracket')
  const error=pupilError(end,norm,pupil.length,terms,basis,tau/wavelength,interval,power)
  result.continuous_pupil={status:'unresolved',error}
  const retained=2*Math.max(...terms.map(t=>Math.hypot(...(basis==='radial'?t.a:t.b))))
  const tail=tailError(tau*radius/wavelength,n,terms.length,basis,retained,tau/wavelength,power)
  result.full_series={status:'unresolved',tail}
  const dir=ends[1]>ends[0]?1:-1
  if(!(dir*ends[0]<-guard&&dir*ends[1]>guard))return result
  for(let panels=1;panels<=64;panels*=2){
    const d=(hi-lo)/panels
    let lower=Infinity,upper=-Infinity
    for(let j=0;j<panels;j++){
      const slope=at(lo+(j+.5)*d).slope
      lower=Math.min(lower,slope-curvature*d/2)
      upper=Math.max(upper,slope+curvature*d/2)
    }
    result.panels=panels
    result.slope_N_nm=[lower,upper]
    if((dir===1?lower:-upper)<=guard*tau/wavelength)continue
    for(let j=0;j<36;j++){
      const mid=(lo+hi)/2
      const value=dir*at(mid).force
      if(Math.abs(value)<=guard){
        const reach=(guard+Math.abs(value))/(dir===1?lower:-upper)
        lo=Math.max(lo,mid-reach)
        hi=Math.min(hi,mid+reach)
        break
      }
      if(value>0)hi=mid
      else lo=mid
    }
    function extend(target,error,label){
      if(!error||!ends.every(x=>Math.abs(x)>guard+error.force_N))return
      const margin=(dir===1?lower:-upper)-guard*tau/wavelength-error.slope_N_nm
      if(margin>0){
        const pad=(error.force_N+guard)/margin
        Object.assign(target,{status:label,error,
          slope_N_nm:[lower-error.slope_N_nm-guard*tau/wavelength,
            upper+error.slope_N_nm+guard*tau/wavelength],
          root_nm:[Math.max(interval[0],lo-pad),Math.min(interval[1],hi+pad)]})
      }
    }
    extend(result.continuous_pupil,error,'unique_fixed_order')
    if(error&&tail)extend(result.full_series,{force_N:error.force_N+tail.force_N,
      slope_N_nm:error.slope_N_nm+tail.slope_N_nm},'unique_series')
    return {...result,status:'unique_discrete',root_nm:[lo,hi],restoring:dir<0}
  }
  return result
}


// Positive Gauss weights and exactness through degree 2N-1 bound
// integration error by twice the aperture span times uniform error.
// Use a Bernstein ellipse for the polar-angle integrands, including
// one extra order for the cosine moment and one factor mu for d/dz.
function pupilError(end,norm,N,terms,basis,k,range,power) {
  const span=k*Math.max(...range.map(Math.abs))
  const m=2*Math.max(...terms.map(t=>Math.hypot(...(basis==='radial'?t.a:t.b))))
  let best=null
  for(const rho of [1.1,1.25,1.5,2,2.5,3,4,5,6,8]){
    const a=end*(rho-1/rho)/4,h=Math.cosh(a)
    let prev=0,p=1,sum=0
    for(let l=1;l<=terms.length+1;l++){
      sum=Math.hypot(sum,p*Math.sqrt((2*l+1)/(2*tau*l*(l+1))))
      const next=((2*l+1)*h*p+(l+1)*prev)/l
      prev=p
      p=next
    }
    const e=4*end*tau*norm*h*h*sum*Math.exp(span*Math.sinh(a)+(1-2*N)*Math.log(rho))/(rho-1)
    const d=e*h
    const unit=power/299792458*(2*m+m*m)
    const force_N=unit*e*(2+e),slope_N_nm=2*unit*k*(e+d+e*d)
    if(e>0&&Number.isFinite(force_N+slope_N_nm)&&(!best||slope_N_nm<best.slope_N_nm))
      best={rho,projection:e,force_N,slope_N_nm}
  }
  return best
}

// Uniform bound for every omitted order of a small passive sphere.
// Normalize regular and irregular Riccati functions by their leading
// powers and bound their residual power series in absolute value.
function tailError(x,n,L,basis,retained,k,power){
  if(!(x>0&&x<=1))return null
  const [u,v]=Array.isArray(n)?n:[n,0]
  const l=L+1,s=x*x/2,b=1+1/l
  const t=s/(2*l+3),z=t*(u*u+v*v)
  const ratio=basis==='radial'?u*u+v*v:1
  const real=basis==='radial'?u*u-v*v:1
  // For all orders >= l, after dividing by order.
  const singularLower=real+1-ratio*(Math.expm1(z+s)+2*s/l*Math.exp(z+s))-
    b*(Math.expm1(z+s)+2*z/(l+1)*Math.exp(z+s))
  if(!(singularLower>0))return null
  let lead=x
  for(let j=1;j<=l;j++)lead*=x*x/((2*j-1)*(2*j+1))
  const numerator=lead*b*Math.exp(t+z)*(ratio*(1+2*t/(l+1))+1+2*z/(l+1))
  if(!(numerator>0&&numerator<singularLower))return null
  const coefficient=numerator/(singularLower-numerator)
  const omitted=2*coefficient
  const force_N=power/299792458*omitted*(2+2*retained+omitted)
  return Number.isFinite(force_N)&&force_N>0?
    {from_order:l,coefficient,force_N,slope_N_nm:2*k*force_N}:null
}
