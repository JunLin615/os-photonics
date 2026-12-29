'use strict'
const conical=require('../os_photonics/conical.cjs')
const vector=require('../os_photonics/vectororders.cjs')
const te=require('../os_photonics/grating.cjs')
const tm=require('../os_photonics/tm.cjs')
const film=require('../os_photonics/film.cjs')
const pi=Math.PI
const input={wavelength_nm:600,period_nm:900,angle_deg:25,azimuth_deg:55,
  thickness_nm:140,fill:0.5,ridge_n:[1.5,0.03],groove_n:1,harmonics:2}
const select=(g,m,side)=>g.orders.find(o=>o.m===m && o.side===side && !o.n)
function check(ok,label) { if (!ok) throw Error(label) }
function near(a,b,tol=1e-10) {
  if (Array.isArray(b)) {
    check(a.length===b.length,'shape')
    b.forEach((v,i)=>near(a[i],v,tol))
  } else check(Math.abs(a-b)<tol,'expected '+b+', got '+a)
}
const dot=(x,y)=>x.reduce((s,v,j)=>s+v*y[j],0)
const sinc=x=>x===0?1:Math.sin(x)/x

// First Born derivative about vacuum, integrated over the shifted ridge.
// Free-space outgoing dyadic projects the incident E onto each output axis.
const delta=1e-4
const weak={...input,fill:0.37,shift_nm:105}
const vary=d=>conical({...weak,ridge_n:Math.sqrt(1+d)})
const positive=vary(delta), negative=vary(-delta)
const k=2*pi/weak.wavelength_nm, q0=Math.cos(weak.angle_deg*pi/180)
for (const o of positive.orders) {
  if (o.m===0) continue
  const q=Math.abs(o.direction[2]), d=weak.thickness_nm
  const u=(q0-o.direction[2])*k*d/2
  const phase=pi/2+u+(o.side==='T'?q*k*d:0)-2*pi*o.m*weak.shift_nm/weak.period_nm
  const factor=k*d*weak.fill*sinc(pi*o.m*weak.fill)*sinc(u)/(2*Math.sqrt(q*q0))
  const other=select(negative,o.m,o.side)
  for (const [i,out] of [o.p_axis,o.s_axis].entries())
    for (const [j,src] of [positive.incident.p_axis,positive.incident.s_axis].entries()) {
      const derivative=o.jones[i][j].map((x,t)=>(x-other.jones[i][j][t])/(2*delta))
      near(derivative,[Math.cos(phase),Math.sin(phase)].map(x=>x*factor*dot(src,out)),1e-7)
    }
}

// Uniform plate at arbitrary azimuth, including reflected p sign and
// unequal port admittances. Compare the independent scalar recursion.
const flat={...input,period_nm:300,substrate_n:1.35,fill:1}
const homogeneous=conical(flat)
for (const [j,polarization] of ['p','s'].entries()) {
  const ref=film({wavelength_nm:600,angle_deg:25,substrate_n:1.35,polarization,
    layers:[{n:input.ridge_n,thickness_nm:140}]})
  const ct=Math.sqrt(1-(Math.sin(25*pi/180)/1.35)**2)
  const amp=Math.sqrt(1.35*ct/q0)
  near(select(homogeneous,0,'R').jones[j][j],ref.r.map(x=>j?x:-x))
  near(select(homogeneous,0,'T').jones[j][j],ref.t.map(x=>x*amp*(j?1:q0/ct)))
  near(select(homogeneous,0,'T').jones[1-j][j],[0,0])
  near(homogeneous.A[j],ref.A)
}

const result=conical(input)
near(result.balance_error,[0,0])
near(result.balance_norm,0)
const elliptic=vector({...input,period_y_nm:250,slices:40,
  indices:[[1,input.ridge_n,input.ridge_n,1]],stokes:[1,0,0,1]})
const L=result.layer_loss[0]
near((result.A[0]+result.A[1])/2-L[0][1][1],elliptic.A,0.0001)
check(Math.hypot(...select(result,0,'T').jones[0][1])>0.01,'specular conversion')
const grid=elliptic
for (const o of result.orders) near(o.jones,select(grid,o.m,o.side).jones,0.0004)

// Independent z discretizations in the coplanar limit.
const planar={...input,azimuth_deg:0,angle_deg:12,harmonics:4}
const coupled=conical(planar)
for (const [j,solve] of [tm,te].entries()) {
  const scalar=solve({...planar,slices:80})
  for (const o of coupled.orders) {
    const r=scalar.orders.find(p=>p.m===o.m), front=o.side==='R'
    const ratio=Math.sqrt(r.q_front[0]/Math.cos(pi/15))
    const factor=j?ratio:(front?-1:1)/ratio
    near(o.jones[j][j],(front?r.r:r.t).map(x=>x*factor),0.0001)
    near(o.jones[1-j][j],[0,0])
  }
  near(coupled.A[j],scalar.A,0.0001)
}

const {thickness_nm,fill,ridge_n,groove_n,...common}=input
const split=conical({...common,layers:[37,103].map(d=>({thickness_nm:d,fill,ridge_n,groove_n}))})
for (const o of result.orders) near(o.jones,select(split,o.m,o.side).jones)
near(split.A,result.A)
check(split.layer_absorption.flat().every(x=>x>0),'passive layer loss')
for (const bad of [{harmonics:0},{harmonics:13},{ridge_n:[1,-0.01]},
  {angle_deg:0,period_nm:600},{layers:[]}]) {
  let rejected=false
  try { conical({...input,...bad}) } catch (e) { rejected=e instanceof RangeError }
  check(rejected,'invalid or unresolved geometry')
}
