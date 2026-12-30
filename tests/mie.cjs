'use strict'

const mie = require('../os_photonics/mie.cjs')
const dipoles = require('../os_photonics/dipoles.cjs')
const run = changes => mie({wavelength_nm:532,radius_nm:150,n:1.5,...changes})
const pi = Math.PI

function near(got,want,tol) {
  if (!(Math.abs(got-want)<=tol)) throw new Error('Got '+got+', expected '+want+' +/- '+tol)
}

// At x=pi, m=2, psi_1(x)=1 and D_1(2*pi)=-1/(2*pi).
// The outgoing solution gives a_1 = w/(w-i B) and b_1 = 0.
const {a,b} = run({wavelength_nm:2,radius_nm:1,n:2}).terms[0]
const w = 3/(4*pi), B = 1-w/pi
near(a[0],w*w/(w*w+B*B),1e-13)
near(a[1],w*B/(w*w+B*B),1e-13)
near(Math.hypot(...b),0,1e-13)

// Rayleigh limit with an absorbing index. Im[(epsilon-1)/(epsilon+2)]
// is 3 Im(epsilon)/|epsilon+2|². Test scattering and absorption separately.
const tiny = run({wavelength_nm:2*pi,radius_nm:0.001,n:[1.5,0.1]})
const eps = 1.5**2-0.1**2, loss = 0.3
const denom = (eps+2)**2+loss**2
near(tiny.Qabs/(4*0.001*3*loss/denom),1,1e-6)
near(tiny.Qsca/(8/3*1e-12*((eps-1)**2+loss**2)/denom),1,1e-6)
near(run({background_n:1.5}).Qext,0,0)

const exact = run({})
function dipoleRatio(radius_nm) {
  const d = dipoles({wavelength_nm:532,spheres:[{center_nm:[0,0,0],radius_nm,n:1.5}]})
  return d.scattering_nm2/run({radius_nm}).scattering_nm2
}
near(dipoleRatio(1),1,1e-5)
if (!(dipoleRatio(150)<0.85)) throw new Error('Expected breakdown of static sphere model')

// Forward optical theorem, backward symmetry and independent angular integration.
const absorbing = run({n:[1.5,0.05]})
const [front,,back] = absorbing.angular
near(4*front.S1[0]/absorbing.size_parameter**2,absorbing.Qext,1e-13)
for (let j=0; j<2; j++) {
  near(front.S1[j],front.S2[j],1e-13)
  near(back.S1[j],-back.S2[j],1e-13)
}
near(absorbing.balance_error_nm2/absorbing.extinction_nm2,0,1e-12)
near(absorbing.angular_error_nm2/absorbing.scattering_nm2,0,1e-12)
if (!(Math.abs(run({polar_nodes:2}).angular_error_nm2)>1)) {
  throw new Error('Coarse polar quadrature should miss angular structure')
}
const finer = run({max_order:13})
near(exact.Qsca,finer.Qsca,1e-12)
near(exact.angular[2].S1[1],finer.angular[2].S1[1],1e-11)
if (!(Math.abs(run({max_order:3}).angular[2].S1[1]-finer.angular[2].S1[1])>0.002)) {
  throw new Error('Truncation should affect complex backscatter')
}

for (const bad of [{radius_nm:0},{n:[1,-0.1]},{max_order:0},{angles_deg:[181]},
  {polar_nodes:1},{wavelength_nm:1}]) {
  let rejected = false
  try { run(bad) } catch (err) { rejected = err instanceof RangeError }
  if (!rejected) throw new Error('Expected invalid input rejection')
}

// Vacuum momentum. Isolate the electric dipole and compare a directional
// series with exact angular integration and deliberately inadequate order.
{
  const q={force_irradiance_W_m2:1000}
  const electric=run({...q,wavelength_nm:2,radius_nm:1,n:2,max_order:1})
  near(electric.momentum.pressure_nm2,electric.extinction_nm2,1e-14)
  const v=run(q),m=v.momentum,rough=run({...q,polar_nodes:2}).momentum
  near(m.angular_difference_nm2,0,1e-8)
  near(m.pressure_nm2,33948.82391397,1e-6)
  near(m.longitudinal_N,1.13241087319e-19,1e-29)
  near(rough.pressure_nm2,m.pressure_nm2,1e-10)
  if(Math.abs(rough.angular_difference_nm2)<8000)throw Error('first moment alias missed')
  const lossy=run({...q,n:[1.5,.01],radius_nm:50})
  near(lossy.momentum.angular_difference_nm2,0,1e-10)
  near(lossy.momentum.pressure_nm2,lossy.extinction_nm2-lossy.momentum.scattered_first_nm2,1e-9)
}

// Compare parity weighting against independent opposite-angle amplitudes.
{
  const q={force_irradiance_W_m2:1000,n:[1.5,.01],angles_deg:[37,143]}
  const incident=run(q),z=[.3,.7],v=run({...q,counter:{amplitude:z}}).standing
  for(const [key,sign] of [["S1",1],["S2",-1]]){
    const [x,y]=incident.angular.map(r=>r[key])
    near(v.angular[0][key][0],x[0]+sign*(z[0]*y[0]-z[1]*y[1]),1e-11)
    near(v.angular[0][key][1],x[1]+sign*(z[1]*y[0]+z[0]*y[1]),1e-11)
  }
  near(v.balance_error_nm2,0,1e-8)
  near(v.angular_difference_nm2,0,1e-8)
  const force=(a,radius_nm)=>run({...q,radius_nm,counter:{amplitude:[0,a]}}).standing
  near(force(1,150).absorption_nm2,2*incident.absorption_nm2,1e-8)
  near(force(1,150).longitudinal_N/force(-1,150).longitudinal_N,-1,1e-10)
  const tiny=force(1,2)
  const re=1.5**2-.01**2,im=.03
  const rayleigh=8*pi*(2*pi/532)*2**3*((re-1)*(re+2)+im**2)/((re+2)**2+im**2)
  near(tiny.longitudinal_N*299792458/(rayleigh*1e-15),1,.001)
}

{
  const k=2*pi/532
  const points=[[0,0,0],[0,0,-150],[30,-60,120],[0,0,78]]
  const empty=run({n:1,max_order:18,interior_nm:points})
  for(const {E,point_nm} of empty.interior){
    near(E[0][0],Math.cos(k*point_nm[2]),1e-13)
    near(E[0][1],Math.sin(k*point_nm[2]),1e-13)
    near(Math.hypot(...E.slice(1).flat()),0,1e-13)
  }
  const grid=require('../os_photonics/voxeliter.cjs').quadrature(12)
  const interior_nm=[],weights=[]
  for(const a of grid)for(const b of grid){
    const r=75*(1+a.mu),h=r*Math.sqrt(1-b.mu*b.mu)
    for(const xy of [[h,0],[0,h]]){
      interior_nm.push([...xy,r*b.mu])
      weights.push(pi*75*a.weight*b.weight*r*r)
    }
  }
  for(const amplitude of [[0,0],[0,1],[.4,-.3]]){
    const o=run({n:[1.5,.01],interior_nm,counter:{amplitude},force_irradiance_W_m2:1000})
    let loss=0,ext=[0,0]
    o.interior.forEach(({E,point_nm,absorption_per_nm},i)=>{
      loss+=weights[i]*absorption_per_nm
      const [x,y]=E[0],t=k*point_nm[2],c=Math.cos(t),s=Math.sin(t)
      const u=1.2499*x-.03*y,v=.03*x+1.2499*y
      ext[0]+=k*weights[i]*(c*v-s*u)
      ext[1]+=k*weights[i]*(amplitude[0]*(c*v+s*u)-amplitude[1]*(c*u-s*v))
    })
    near(loss,o.standing.absorption_nm2,1e-7)
    ext.forEach((v,i)=>near(v,o.standing.extinction_by_wave_nm2[i],1e-7))
  }
}

{
  const q={n:[1.5,.01],force_irradiance_W_m2:1000,counter:{amplitude:[0,1]}}
  const low=run({...q,absorption_nodes:8}).heating
  const high=run({...q,absorption_nodes:16}).heating
  near(high.total_W,high.absorbed_W,1e-22)
  near(low.centroid_z_nm,high.centroid_z_nm,1e-6)
  const r=high.rings[80]
  const phi=.37
  const spot=run({...q,interior_nm:[[r.rho_nm*Math.cos(phi),r.rho_nm*Math.sin(phi),r.z_nm]]})
  near(r.watts*(1+r.cos2*Math.cos(2*phi)),
    spot.interior[0].absorption_per_nm*r.volume_nm3*1e-15,1e-25)
  const clear=run({...q,n:1.5,absorption_nodes:4}).heating
  if(clear.total_W!==0||clear.centroid_z_nm!==null)throw Error('zero heat')
}

// A quarter turn applied to both coordinates and the vector field
// multiplies each m=±1 mode by ∓i. Integrate its dissipative overlap.
{
  const points=[],weights=[],q=require('../os_photonics/voxeliter.cjs').quadrature(10)
  for(const a of q)for(const b of q){
    const r=75*(1+a.mu),h=r*Math.sqrt(1-b.mu*b.mu)
    for(const xy of [[h,0],[0,h],[-h,0],[0,-h]])points.push([...xy,r*b.mu])
    weights.push(pi/2*75*a.weight*b.weight*r*r)
  }
  for(const sign of [-1,1]){
    const r=run({n:[1.5,.01],force_irradiance_W_m2:1000,interior_nm:points,
      counter:{amplitude:[.2,.7]},incident_xy:[[.6,0],[0,sign*.8]]})
    let overlap=0
    for(const [i,w] of weights.entries())for(let j=0;j<4;j++){
      const E=r.interior[4*i+j].E,[x,y,z]=r.interior[4*i+(j+3)%4].E
      const rotated=[y.map(t=>-t),x,z]
      E.forEach(([u,v],l)=>overlap+=w*(v*rotated[l][0]-u*rotated[l][1]))
    }
    near(r.standing.axial_torque_N_m,.03*overlap*1e-24/299792458,1e-37)
    if(sign*r.standing.axial_torque_N_m<=0)throw Error('torque sign')
  }
}

{
  const q={radius_nm:142,n:[1.5,.01],counter:{amplitude:[0,1]},
    force_irradiance_W_m2:1000,force_tail:true}
  const ref=run({...q,max_order:15})
  const coarse=run({...q,max_order:4})
  if(coarse.standing.truncation.status!=='unresolved')throw Error('weak denominator')
  for(const L of [5,6,7]){
    const r=run({...q,max_order:L})
    for(const key of ['standing','momentum']){
      const t=r[key].truncation
      if(t.status!=='bounded'||t.sign!=='positive')throw Error('missing tail')
      near(r[key].longitudinal_N,ref[key].longitudinal_N,t.force_N)
      near(r[key].scattered_first_nm2,ref[key].scattered_first_nm2,t.recoil_nm2)
      for(const term of ref.terms.slice(L)){
        const limit=t.coefficient*t.decay**(term.l-L-1)
        for(const v of [term.a,term.b])if(Math.hypot(...v)>limit)throw Error('omitted coefficient')
      }
    }
  }
  const symmetric=run({...q,counter:{amplitude:[1,0]},max_order:6})
  if(symmetric.standing.truncation.sign!=='unresolved')throw Error('zero pressure')
}

{
  const q={radius_nm:142,n:[1.5,.01],counter:{amplitude:[0,1]},
    force_irradiance_W_m2:1000,max_order:7}
  const radius_nm=[141.98,142.02]
  const covered=run({...q,force_range:{radius_nm,panels:64}}).standing.radius_bound
  const coarse=run({...q,force_range:{radius_nm,panels:1}}).standing.radius_bound
  if(covered.sign!=='positive'||coarse.sign!=='unresolved')throw Error('radius sign')
  for(const r of [141.98,141.991,142.003,142.02]){
    const f=run({...q,radius_nm:r,max_order:15}).standing.longitudinal_N
    if(!(covered.force_N[0]<f&&f<covered.force_N[1]))throw Error('radius coverage')
  }
  const wider=run({...q,force_range:{radius_nm:[141.9,142.1],panels:32}}).standing.radius_bound
  const end=run({...q,radius_nm:142.1,max_order:15}).standing.longitudinal_N
  if(!(wider.sign==='unresolved'&&wider.force_N[0]<=end&&end<0))throw Error('missed crossing')
  const one=run({force_irradiance_W_m2:1000,force_range:{radius_nm:[149.9,150.1],panels:4}})
  if(one.momentum.radius_bound.sign!=='positive')throw Error('single beam')
}

{
  const q={radius_nm:142,n:[1.5,.01],force_irradiance_W_m2:1000,counter:{amplitude:[0,1]}}
  const envelope=index_radius=>run({...q,max_order:7,
    force_range:{radius_nm:[141.98,142.02],panels:64,index_radius}}).standing.radius_bound
  const r=envelope(.00005)
  if(r.sign!=='positive'||envelope(.0001).sign!=='unresolved')throw Error('material uncertainty')
  for(let i=0;i<8;i++){
    const t=i*pi/4
    const n=[1.5+.00005*Math.cos(t),.01+.00005*Math.sin(t)]
    const f=run({...q,n,radius_nm:i%2?141.98:142.02,max_order:15}).standing.longitudinal_N
    if(!(r.force_N[0]<f&&f<r.force_N[1]))throw Error('material witness')
  }
  const edge=run({...q,n:[1.501,.01],radius_nm:142.02,max_order:15}).standing.longitudinal_N
  if(!(edge<0&&envelope(.001).force_N[0]<edge))throw Error('index reversal')
}

{
  const q={radius_nm:142.08,n:[1.5,.01],force_irradiance_W_m2:1000,
    counter:{amplitude:[0,1]},max_order:7}
  const range={radius_error_nm:.02,index_radius:.00015}
  const model=run({...q,coefficient_range:range}).standing.coefficient_range
  if(model.status!=='bounded')throw Error('Expected bounded channels')
  for(const sign of [-1,1])for(let i=0;i<8;i++){
    const c=Math.cos(i*pi/4),s=Math.sin(i*pi/4)
    const v={...q,radius_nm:q.radius_nm+sign*range.radius_error_nm,
      n:[1.5+c*range.index_radius,.01+s*range.index_radius]}
    const coarse=run(v),fine=run({...v,max_order:15})
    for(const row of model.terms)for(const key of ['a','b']){
      const {center,radius,index,error}=row[key]
      const [x,y]=coarse.terms[row.l-1][key]
      const dr=x-center[0]-radius[0]*sign-index[0]*c+index[1]*s
      const di=y-center[1]-radius[1]*sign-index[1]*c-index[0]*s
      if(!(Math.hypot(dr,di)<=error))throw Error('Missed affine coefficient')
    }
    for(const [j,row] of coarse.standing.angular.entries())for(const key of ['S1','S2'])
      for(let h=0;h<2;h++)near(row[key][h],fine.standing.angular[j][key][h],2*model.amplitude_tail)
  }
  for(const bad of [{},null,{...range,index_radius:.02},{...range,radius_error_nm:-1}]){
    let rejected=false
    try{run({...q,coefficient_range:bad})}catch{rejected=true}
    if(!rejected)throw Error('Invalid coefficient uncertainty')
  }
}
