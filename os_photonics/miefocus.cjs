'use strict'
const mie=require('./mie.cjs')
const quadrature=require('./voxeliter.cjs').quadrature
const tau=2*Math.PI

// m=0 vector harmonics reduce to one normalized associated Legendre
// function. A meridional pupil excites electric multipoles, an azimuthal
// pupil magnetic ones. The sharp pupil edge stays in the direct field.
module.exports=function miefocus({wavelength_nm,radius_nm,n,background_n=1,source,power_W,
  na,basis='radial',max_order,nodes=32,matched=false,interior_nodes}) {
  if (!(typeof matched==='boolean'&&typeof source==='string'&&source.trim()&&Number.isFinite(power_W)&&power_W>0&&
    Number.isFinite(na)&&na>0&&na<=background_n&&['radial','azimuthal'].includes(basis)&&
    Number.isInteger(nodes)&&nodes>=4&&nodes<=192)) throw Error('Invalid focused sphere')
  const {terms,estimated_order}=mie({wavelength_nm,radius_nm,n,background_n,max_order,angles_deg:[]})
  const end=Math.asin(na/background_n),omega=2*tau*Math.sin(end/2)**2
  const norm=1/Math.sqrt(omega)
  function at(theta) {
    let prev=0,p=1
    return terms.map(({l})=>{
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
      return {functions:at(theta),solid:tau*weight*(b-a)/2*Math.sin(theta)}
    })
  }
  const pupil=zone(0,end)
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
  const transmitted_W=collected_W+power(zone(end,Math.PI/2),0)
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
  return {...(matched?{matched:reception}:{}),...(inside?{inside}:{}),source,basis,power_W,nodes,estimated_order,max_order:terms.length,modes,
    reflected_W,collected_W,transmitted_W,scattered_W,absorbed_W,extinction_W,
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
    return scale(mul(phase,c),2*tau*coefficient)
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
