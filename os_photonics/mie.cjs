'use strict'

// Lorenz-Mie expansion with outgoing h^(1). Complex pairs are [re,im].
const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const abs2 = ([a,b]) => a*a+b*b
const conj = ([a,b]) => [a,-b]
const array = (n,fn) => Array.from({length:n}, (_,i) => fn(i))
const pi = Math.PI

function check(test, message) {
  if (!test) throw new RangeError(message)
}

// Gauss-Legendre nodes in mu = cos(theta), including the solid angle
// Jacobian. Newton iteration uses Legendre polynomials by recurrence.
function quadrature(n) {
  return array(n,i => {
    let x = Math.cos(pi*(i+0.75)/(n+0.5))
    for (let j=0; j<30; j++) {
      let P = 1, prev = 0
      for (let l=1; l<=n; l++) {
        const next = ((2*l-1)*x*P-(l-1)*prev)/l
        prev = P
        P = next
      }
      const derivative = n*(prev-x*P)/(1-x*x)
      if (Math.abs(P/derivative)<2e-15) {
        return {mu:x,weight:2/((1-x*x)*derivative**2)}
      }
      x -= P/derivative
    }
    throw new RangeError('Angular quadrature did not converge')
  })
}

// Real external Riccati-Bessel functions psi = x j_l, chi = -x y_l.
// Miller downward recurrence is stable for the regular solution beyond x.
function external(x,L) {
  const top = Math.max(L+24,Math.ceil(x)+48)
  const psi = []
  psi[top+1] = 0
  psi[top] = 1
  for (let l=top; l>0; l--) psi[l-1] = (2*l+1)/x*psi[l]-psi[l+1]
  const p0 = Math.sin(x), p1 = p0/x-Math.cos(x)
  const norm = Math.abs(p0)>Math.abs(p1) ? p0/psi[0] : p1/psi[1]
  const chi = [Math.cos(x),Math.cos(x)/x+Math.sin(x)]
  for (let l=1; l<L; l++) chi[l+1] = (2*l+1)/x*chi[l]-chi[l-1]
  return {psi:psi.slice(0,L+1).map(p => p*norm),chi}
}

// Carry D_l = psi'_l(z)/psi_l(z) as a scaled pair P/Q so that a zero
// of psi_l inside the particle does not require division by zero.
function internal(z,L) {
  const top = Math.max(L,Math.ceil(Math.hypot(...z)))+72
  const inv = scale(conj(z),1/abs2(z))
  const D = []
  let P = [0,0], Q = [1,0]
  for (let l=top; l>1; l--) {
    const h = scale(inv,l)
    const denominator = add(P,mul(h,Q))
    const numerator = sub(mul(h,denominator),Q)
    const invNorm = 1/Math.max(Math.hypot(...numerator),Math.hypot(...denominator))
    P = scale(numerator,invNorm)
    Q = scale(denominator,invNorm)
    if (l<=L+1) D[l-1] = {P,Q}
  }
  return D
}

function coefficients(x,m,L) {
  const {psi,chi} = external(x,L)
  const D = internal(scale(m,x),L)
  return array(L,i => {
    const l = i+1
    const {P,Q} = D[l]
    function channel(p,q) {
      const w = add(p,scale(q,l/x))
      const A = sub(scale(w,psi[l]),scale(q,psi[l-1]))
      const B = sub(scale(w,chi[l]),scale(q,chi[l-1]))
      const denom = sub(A,mul([0,1],B))
      const inv = 1/abs2(denom)
      // Wronskian form of Re(c) - |c|² avoids subtracting scattering
      // from extinction for weak absorption.
      return {c:scale(mul(A,conj(denom)),inv), loss:-mul(p,conj(q))[1]*inv}
    }
    if (m[0]===1 && m[1]===0) return {l,a:[0,0],b:[0,0],loss:0,electric_loss:0,magnetic_loss:0}
    const a = channel(P,mul(m,Q)), b = channel(mul(m,P),Q)
    return {l,a:a.c,b:b.c,loss:a.loss+b.loss,electric_loss:a.loss,magnetic_loss:b.loss}
  })
}

function amplitude(terms,mu,k) {
  let prev = 0, p = 1, S1 = [0,0], S2 = [0,0]
  for (const {l,a,b} of terms) {
    const tau = l*mu*p-(l+1)*prev
    const w = (2*l+1)/(l*(l+1))
    S1 = add(S1,add(scale(a,w*p),scale(b,w*tau)))
    S2 = add(S2,add(scale(a,w*tau),scale(b,w*p)))
    const next = ((2*l+1)*mu*p-(l+1)*prev)/l
    prev = p
    p = next
  }
  const differential_nm2_sr = (abs2(S1)+abs2(S2))/(2*k*k)
  return {S1,S2,differential_nm2_sr}
}

function firstMoment(terms,k){
    const inner=(a,b)=>a[0]*b[0]+a[1]*b[1]
    let series=0
    for(let i=0;i<terms.length;i++){
      const {l,a,b}=terms[i], next=terms[i+1]
      series+=(2*l+1)/(l*(l+1))*inner(a,b)
      if(next)series+=l*(l+2)/(l+1)*(inner(a,next.a)+inner(b,next.b))
    }
    return 4*pi*series/k**2
}

function pair(terms,k,I,z,nodes,angles_deg) {
  // Common lab x polarization. Sphere centered at phase origin.
  // Backward illumination reverses spatial parity of electric and
  // magnetic multipoles differently.
  let scattering=0,absorption=0
  const driven=terms.map(({l,a,b,electric_loss,magnetic_loss})=>{
    const sign=l%2?1:-1
    const u=add([1,0],scale(z,sign)),v=sub([1,0],scale(z,sign))
    const A=mul(a,u),B=mul(b,v)
    const scaleArea=2*pi*(2*l+1)/k**2
    scattering+=scaleArea*(abs2(A)+abs2(B))
    absorption+=scaleArea*(electric_loss*abs2(u)+magnetic_loss*abs2(v))
    return {l,a:A,b:B}
  })
  const area=4*pi/k**2
  const forward=amplitude(terms,1,k).S1,back=amplitude(terms,-1,k).S1
  const plus=area*add(forward,mul(z,back))[0]
  const minus=area*mul(conj(z),add(back,mul(z,forward)))[0]
  let integrated=0,first=0
  for(const {mu,weight} of quadrature(nodes)){
    const ds=2*pi*weight*amplitude(driven,mu,k).differential_nm2_sr
    integrated+=ds
    first+=mu*ds
  }
  const moment=firstMoment(driven,k)
  const force=(plus-minus-moment)*I*1e-18/299792458
  check([force,integrated,first,scattering,absorption,I*abs2(z)].every(Number.isFinite),
    "unresolved counter illumination")
  return {irradiance_W_m2:I,counter_irradiance_W_m2:I*abs2(z),
    extinction_by_wave_nm2:[plus,minus],absorption_nm2:absorption,
    scattering_nm2:scattering,balance_error_nm2:plus+minus-absorption-scattering,
    angular_error_nm2:integrated-scattering,scattered_first_nm2:moment,
    angular_difference_nm2:first-moment,longitudinal_N:force,
    angular:angles_deg.map(angle_deg=>({angle_deg,...amplitude(driven,Math.cos(angle_deg*pi/180),k)}))}
}

module.exports = function mie({
  wavelength_nm,radius_nm,n,background_n=1,force_irradiance_W_m2:I,counter,force_range,coefficient_range,force_tail=false,incident_xy,absorption_nodes,interior_nm,angles_deg=[0,90,180],max_order,polar_nodes
}) {
  check([wavelength_nm,radius_nm,background_n].every(v => Number.isFinite(v) && v>0),
    'Positive vacuum wavelength, radius and real background index required')
  if (Number.isFinite(n)) n = [n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) && n[0]>0 && n[1]>=0,
    'Expected passive absolute index n or [n,k]')
  check(Array.isArray(angles_deg) && angles_deg.every(v => Number.isFinite(v) && v>=0 && v<=180),
    'Expected scattering angles in [0,180] degrees')
  const m = scale(n,1/background_n)
  const k = 2*pi*background_n/wavelength_nm
  const x = k*radius_nm
  check(x>=1e-4 && x<=100 && x*Math.hypot(...m)<=500 && x*Math.hypot(...m)>=1e-6,
    'Require 1e-4 <= size parameter <= 100 and 1e-6 <= internal size <= 500')
  const estimate = Math.ceil(x+4*Math.cbrt(x)+2)
  const L = max_order===undefined ? estimate : max_order
  check(Number.isInteger(L) && L>=1 && L<=estimate+12, 'Expected 1 to estimated order + 12')
  const nodes = polar_nodes===undefined ? L+1 : polar_nodes
  check(Number.isInteger(nodes) && nodes>=2 && nodes<=192,'Expected 2 to 192 polar nodes')
  const terms = coefficients(x,m,L)
  let Qsca = 0, Qext = 0, Qabs = 0
  for (const {l,a,b,loss} of terms) {
    const weight = 2*(2*l+1)/(x*x)
    Qsca += weight*(abs2(a)+abs2(b))
    Qext += weight*(a[0]+b[0])
    Qabs += weight*loss
  }
  const area = pi*radius_nm**2
  const scattering_nm2 = area*Qsca, absorption_nm2 = area*Qabs, extinction_nm2 = area*Qext
  const angular = angles_deg.map(angle_deg => ({
    angle_deg,...amplitude(terms,Math.cos(angle_deg*pi/180),k)
  }))
  let first=0
  const integrated_nm2 = 2*pi*quadrature(nodes).reduce((sum,{mu,weight}) => {
    const v=weight*amplitude(terms,mu,k).differential_nm2_sr
    first+=mu*v
    return sum+v
  },0)
  let momentum
  if(I!==undefined){
    check(background_n===1 && Number.isFinite(I) && I>0,
      'radiation force requires vacuum and positive irradiance')
    const moment=firstMoment(terms,k)
    const pressure=absorption_nm2+(scattering_nm2-moment)
    const factor=I*1e-18/299792458
    momentum={irradiance_W_m2:I,scattered_first_nm2:moment,
      pressure_nm2:pressure,longitudinal_N:pressure*factor,
      angular_difference_nm2:2*pi*first-moment,
      closure_N:(extinction_nm2-moment-pressure)*factor}
    check(Object.values(momentum).every(Number.isFinite),'unresolved force')
  }
  const balance_error_nm2 = extinction_nm2-scattering_nm2-absorption_nm2
  const angular_error_nm2 = integrated_nm2-scattering_nm2
  check([Qsca,Qext,Qabs,balance_error_nm2,angular_error_nm2].every(Number.isFinite),
    'Nonfinite series result, check material and length scales')
  let spin=0,Q=1,U=0
  if(incident_xy!==undefined){
    check(Array.isArray(incident_xy)&&incident_xy.length===2&&incident_xy.every(
      v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite))&&
      Math.abs(Math.hypot(...incident_xy.flat())-1)<1e-12,'Expected unit xy Jones pair')
    const norm=Math.hypot(...incident_xy.flat())
    incident_xy=incident_xy.map(v=>scale(v,1/norm))
    const [X,Y]=incident_xy
    const cross=mul(conj(X),Y),power=abs2(X)+abs2(Y)
    Q=(abs2(X)-abs2(Y))/power
    U=2*cross[0]/power
    spin=2*cross[1]/power
  }
  let standing
  if(counter!==undefined){
    check(momentum&&counter&&Array.isArray(counter.amplitude)&&counter.amplitude.length===2&&
      counter.amplitude.every(Number.isFinite)&&Object.keys(counter).length===1,
      "use counter.amplitude for same laboratory polarization with vacuum force")
    standing=pair(terms,k,I,counter.amplitude,nodes,angles_deg)
  }
  const interior=interior_nm===undefined?undefined:
    interiorFields(interior_nm,radius_nm,k,x,m,L,counter?.amplitude,incident_xy)
  check(typeof force_tail==='boolean'&&(!force_tail||momentum),'force_tail requires vacuum irradiance')
  if(force_tail){
    const bound=require('./mieTail.cjs')
    momentum.truncation=bound(x,m,L,k,{...momentum,scattering_nm2})
    if(standing)standing.truncation=bound(x,m,L,k,standing,counter.amplitude)
  }
  if(coefficient_range!==undefined){
    check(standing,'coefficient_range requires vacuum standing illumination')
    standing.coefficient_range=require('./mieRadius.cjs').affine(coefficient_range,k,x,m,terms)
  }
  if(force_range!==undefined){
    check(momentum,'force_range requires vacuum irradiance')
    const channel=standing??momentum
    const z=counter?.amplitude??[0,0]
    channel.radius_bound=require('./mieRadius.cjs')(force_range,k,m,L,I,z,R=>{
      const terms=coefficients(k*R,m,L)
      return {terms,channel:pair(terms,k,I,z,L+1,[])}
    })
  }
  let heating
  if(absorption_nodes!==undefined){
    check(momentum&&Number.isInteger(absorption_nodes)&&absorption_nodes>=2&&absorption_nodes<=32,
      'Use vacuum irradiance and absorption_nodes 2..32')
    const target=(standing??{absorption_nm2}).absorption_nm2*I*1e-18
    heating=heatRings(absorption_nodes,radius_nm,k,x,m,L,counter?.amplitude,I,target,Q,U)
  }
  if(momentum&&incident_xy!==undefined){
    const factor=spin*I*1e-18/(k*1e9*299792458)
    momentum.axial_torque_N_m=factor*absorption_nm2
    if(standing)standing.axial_torque_N_m=factor*standing.absorption_nm2
    check(Number.isFinite(momentum.axial_torque_N_m)&&(!standing||Number.isFinite(standing.axial_torque_N_m)),
      'Unresolved axial torque')
  }
  return {...(incident_xy?{incident_xy}:{}),...(heating?{heating}:{}),...(interior?{interior}:{}),...(standing?{standing}:{}),...(momentum?{momentum}:{}),size_parameter:x,estimated_order:estimate,max_order:L,polar_nodes:nodes,
    Qext,Qsca,Qabs,extinction_nm2,scattering_nm2,absorption_nm2,balance_error_nm2,
    integrated_nm2,angular_error_nm2,angular,terms}
}

module.exports.external=external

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
module.exports.regular=regular

function internalCoefficient(l,electric,x,z,m,psi,chi){
  const xi=l=>[psi[l],-chi[l]]
  const {j,tangent}=regular(z,l)
  const P=mul(z,j),D=mul(z,tangent)
  const dxi=add(xi(l-1),scale(xi(l),-l/x))
  const den=add(mul(electric?mul(m,P):P,dxi),scale(mul(electric?D:mul(m,D),xi(l)),-1))
  const c=scale(mul(m,[den[1],den[0]]),1/abs2(den))
  return c
}
module.exports.internalCoefficient=internalCoefficient

function interiorFields(points,R,k,x,m,L,counter,jones){
  const z=scale(m,x)
  check(x<=8&&Math.hypot(...z)<=8&&Array.isArray(points)&&points.length>0&&points.length<=4096,
    'Require internal and external sizes <=8 and 1..4096 points')
  const {psi,chi}=external(x,L)
  const modes=array(L,i=>{
    const l=i+1,factor=(2*l+1)/(l*(l+1))
    const phase=[[1,0],[0,1],[-1,0],[0,-1]]
    const weight=e=>scale(mul(phase[(e?l-1:l)%4],internalCoefficient(l,e,x,z,m,psi,chi)),factor)
    return {l,M:weight(false),N:weight(true)}
  })
  return points.map(point_nm=>{
    check(Array.isArray(point_nm)&&point_nm.length===3&&point_nm.every(Number.isFinite)&&
      Math.hypot(...point_nm)<=R,'Expected points within the sphere')
    const [X,Y,Z]=point_nm,h=Math.hypot(X,Y),r=Math.hypot(X,Y,Z)
    const c=h?X/h:1,s=h?Y/h:0,t=r?h/r:0
    const radial=modes.map(({l})=>regular(scale(m,k*r),l))
    function wave(sign,c,s){
      const u=r?sign*Z/r:1
      let prev=0,p=1,Er=[0,0],Et=[0,0],Ep=[0,0]
      for(const [i,{l,M,N}] of modes.entries()){
        const {ratio,tangent,j}=radial[i],tau=l*u*p-(l+1)*prev
        const v=mul(M,j),w=mul(N,tangent)
        Er=add(Er,scale(mul(N,ratio),c*l*(l+1)*t*p))
        Et=add(Et,scale(add(scale(v,p),scale(w,tau)),c))
        Ep=add(Ep,scale(add(scale(v,tau),scale(w,p)),-s))
        const next=((2*l+1)*u*p-(l+1)*prev)/l
        prev=p
        p=next
      }
      const horizontal=add(scale(Er,t),scale(Et,u))
      return [sub(scale(horizontal,c),scale(Ep,s)),add(scale(horizontal,s),scale(Ep,c)),
        scale(sub(scale(Er,u),scale(Et,t)),sign)]
    }
    function drive(sign){
      const a=wave(sign,c,s)
      if(!jones)return a
      // Rotate the x solution by +90 degrees about z for the y basis.
      const b=wave(sign,s,-c),y=[scale(b[1],-1),b[0],b[2]]
      return a.map((v,j)=>add(mul(jones[0],v),mul(jones[1],y[j])))
    }
    const E=drive(1)
    if(counter)drive(-1).forEach((v,j)=>E[j]=add(E[j],mul(counter,v)))
    const absorption_per_nm=2*k*m[0]*m[1]*E.reduce((a,b)=>a+abs2(b),0)
    check(Number.isFinite(absorption_per_nm),'Unresolved internal field')
    return {point_nm,E,absorption_per_nm}
  })
}

// For x linear polarization all azimuthal structure of |E|² is
// constant plus cos(2φ), including counterpropagating illumination.
function heatRings(count,R,k,x,m,L,counter,I,target,Q,U){
  const q=quadrature(count),points=[],rings=[]
  for(const a of q)for(const b of q){
    const r=R*(1+a.mu)/2,rho_nm=r*Math.sqrt(1-b.mu*b.mu),z_nm=r*b.mu
    const volume_nm3=pi*R*a.weight*b.weight*r*r
    points.push([rho_nm,0,z_nm],[0,rho_nm,z_nm])
    rings.push({rho_nm,z_nm,volume_nm3})
  }
  const samples=interiorFields(points,R,k,x,m,L,counter)
  let total_W=0,z=0,xx=0,yy=0,xy=0
  rings.forEach((v,i)=>{
    const a=samples[2*i].absorption_per_nm,b=samples[2*i+1].absorption_per_nm
    const beta=a+b?(a-b)/(a+b):0
    const den=Math.max(1,Math.hypot(Q,U))
    v.cos2=beta*Q/den
    v.sin2=beta*U/den
    v.watts=(a+b)/2*v.volume_nm3*I*1e-18
    total_W+=v.watts
    z+=v.watts*v.z_nm
    xx+=v.watts*v.rho_nm**2*(.5+.25*v.cos2)
    xy+=v.watts*v.rho_nm**2*.25*v.sin2
    yy+=v.watts*v.rho_nm**2*(.5-.25*v.cos2)
  })
  check([total_W,z,xx,yy,target].every(Number.isFinite),'Unresolved sphere heat')
  return {rings,total_W,absorbed_W:target,error_W:total_W-target,
    centroid_z_nm:total_W?z/total_W:null,
    cross_xy_nm2:total_W?xy/total_W:null,
    second_xy_nm2:total_W?[xx/total_W,yy/total_W]:null}
}

module.exports.pair=pair
