'use strict'
const crossed=require('./crossed.cjs')
const pi=Math.PI
function check(ok,msg) { if (!ok) throw new RangeError(msg) }
const add=([a,b],[c,d])=>[a+c,b+d]
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const scale=([a,b],v)=>[a*v,b*v]
const conj=([x,y])=>[x,-y]
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)
const power=v=>v.reduce((s,z)=>s+dot(z,z),0)
const key=({side,m,n,polarization})=>[side,m,n,polarization].join(',')
const pair=['p','s']
function align(a,b) {
  const v=dot(a,b)
  check(Math.abs(Math.abs(v)-1)<1e-10,'Ill-defined order basis')
  return v<0?-1:1
}

// Cholesky on the tolerance-shifted Hermitian deficit. Unlike checking
// each column alone this also tests arbitrary coherent superpositions.
function positive(A,tol) {
  const L=A.map(()=>[])
  for (let i=0;i<A.length;i++) for (let j=0;j<=i;j++) {
    let value=A[i][j]
    for (let k=0;k<j;k++) value=add(value,scale(mul(L[i][k],conj(L[j][k])),-1))
    if (i===j) {
      if (!(value[0]+tol>0)) return false
      L[i][j]=[Math.sqrt(value[0]+tol),0]
    } else L[i][j]=scale(value,1/L[j][j][0])
  }
  return true
}

function assemble(device,shifts,source) {
  const {angle_deg:theta=0,incident_n:n=1,substrate_n:ns=1,wavelength_nm:w}=device
  const k=n*Math.sin(theta*pi/180)
  check(Math.abs(k)<ns,'Rear zero order must propagate')
  const back={...device,incident_n:ns,substrate_n:n,angle_deg:Math.asin(k/ns)*180/pi}
  if (device.layers) back.layers=device.layers.slice().reverse()
  const forward=crossed(device),rear=crossed(back)
  const ports=[],lookup=new Map()
  for (const side of ['front','rear']) {
    const front=side==='front',index=front?n:ns
    for (const o of forward.orders.filter(o=>o.side===(front?'R':'T'))) {
      const [x,y,z]=o.direction
      const outgoing=[x,y,z],incoming=[x,y,-z]
      const q=index*Math.abs(z)
      const phase=2*pi*shifts[front?0:1]*q/w
      check(phase<1e8,'Unresolved reference phase')
      const tangential=front?o.p_axis.map(x=>-x):o.p_axis
      for (const polarization of pair) {
        const port={side,m:o.m,n:o.n,polarization,q_over_k0:q,incoming,outgoing,
          s_axis:o.s_axis,reference_phase_rad:phase,
          E_in:polarization==='p'?[tangential[0],tangential[1],-tangential[2]]:o.s_axis,
          E_out:polarization==='p'?tangential:o.s_axis}
        lookup.set(key(port),ports.length)
        ports.push(port)
      }
    }
  }
  const cost=[forward,rear].reduce((s,r)=>
    s+1+2*Math.ceil((r.orders.filter(o=>o.side==='R').length-1)/2),0)
  check(cost*(theta?2:1)*(device.layers?.length??1)*(2*(device.harmonics??1)+1)**6<=110000,
    'Reduce propagating orders, layers or harmonic cutoff')
  const S=ports.map(()=>Array(ports.length).fill(null))
  function column(front,entry,polarization,orders,col) {
    const side=front?'front':'rear'
    const i=lookup.get(key({...entry,side,polarization}))
    check(i!==undefined,'Unknown launch order')
    const incoming=align(entry.s_axis,ports[i].s_axis)
    for (const o of orders) {
      const sideOut=o.side==='R'?side:(front?'rear':'front')
      for (const [u,pol] of pair.entries()) {
        const j=lookup.get(key({...o,side:sideOut,polarization:pol}))
        check(j!==undefined,'Inconsistent propagating order sets')
        // crossed uses p=s×k. Reflection reverses the tangential p axis.
        const sign=incoming*align(o.s_axis,ports[j].s_axis)*(o.side==='R' && u===0?-1:1)
        const phase=ports[i].reference_phase_rad+ports[j].reference_phase_rad
        S[j][i]=mul(scale((o.columns??o.jones)[u][col],sign),[Math.cos(phase),Math.sin(phase)])
      }
    }
  }
  let evaluations=2
  for (const [front,profile,base] of [[true,device,forward],[false,back,rear]]) {
    const zero={m:0,n:0,s_axis:base.incident.s_axis}
    pair.forEach((pol,j)=>column(front,zero,pol,base.orders,j))
    const rest=base.orders.filter(o=>o.side==='R' && (o.m||o.n))
    for (let j=0;j<rest.length;j+=2) for (const pol of pair) {
      const inputs=[rest[j],rest[j+1]??zero].map(({m,n})=>({m,n,
        jones:pol==='p'?[[1,0],[0,0]]:[[0,0],[1,0]],amplitude_sqrt_W:[1,0]}))
      const r=crossed({...profile,coherent:{source,inputs}}).coherent
      evaluations++
      column(front,r.inputs[0],pol,r.orders,0)
      if (rest[j+1]) column(front,r.inputs[1],pol,r.orders,1)
    }
  }
  check(S.every(row=>row.every(z=>z && z.every(Number.isFinite))),'Missing scattering coefficient')
  return {ports,S,lookup,evaluations}
}

module.exports=function crossedports({source,device,reference_shift_nm:shifts=[0,0],incident=[]}) {
  check(typeof source==='string' && source.trim() && device &&
    [undefined,'crossed'].includes(device.task) &&
    ['coherent','beam','receiver','nearfield','staggered_grid','static_cell','longitudinal_harmonics']
      .every(k=>device[k]===undefined),'Supply provenance and a Fourier crossed device')
  check(Array.isArray(shifts) && shifts.length===2 && shifts.every(x=>Number.isFinite(x) && x>=0),
    'Use two outward reference distances in nm')
  const h=device.harmonics??1,theta=device.angle_deg??0
  const layers=device.layers??[device]
  check(Array.isArray(layers) && layers.length*(2*h+1)**6*(theta?2:1)*2<=110000,
    'Reduce port basis or layer count')
  const {ports,S,lookup,evaluations}=assemble(device,shifts,source)
  const reverse=theta?assemble({...device,angle_deg:-theta},shifts,source):{ports,S,lookup,evaluations:0}
  const mapping=ports.map(({side,m,n,polarization,s_axis})=>{
    const j=reverse.lookup.get(key({side,m:-m,n:-n,polarization}))
    check(j!==undefined,'Missing reciprocal partner')
    return {j,sign:align(s_axis,reverse.ports[j].s_axis)}
  })
  let reciprocity_error=0,unitarity_error=0
  const loss=S.map((row,i)=>row.map((z,j)=>{
    const a=mapping[i],b=mapping[j]
    const delta=add(z,scale(reverse.S[b.j][a.j],-a.sign*b.sign))
    reciprocity_error=Math.max(reciprocity_error,Math.hypot(...delta))
    const value=S.reduce((v,r)=>add(v,scale(mul(conj(r[i]),r[j]),-1)),[i===j?1:0,0])
    unitarity_error+=dot(value,value)
    return value
  }))
  unitarity_error=Math.sqrt(unitarity_error)
  const incoming=ports.map(()=>[0,0]),used=new Set()
  check(Array.isArray(incident),'Use an array of incident channel amplitudes')
  for (const item of incident) {
    check(item && typeof item==='object','Expected incident channel')
    const i=lookup.get(key(item)),v=item.amplitude_sqrt_W
    check(Number.isInteger(item.m) && Number.isInteger(item.n) && i!==undefined && !used.has(i) &&
      Array.isArray(v) && v.length===2 && v.every(Number.isFinite),'Invalid or duplicate channel')
    incoming[i]=v
    used.add(i)
  }
  const outgoing=S.map(row=>row.reduce((s,z,i)=>add(s,mul(z,incoming[i])),[0,0]))
  const incident_W=power(incoming),outgoing_W=power(outgoing)
  check([incident_W,outgoing_W,unitarity_error,reciprocity_error].every(Number.isFinite),'Unresolved power')
  const depth=layers.reduce((s,l)=>s+l.thickness_nm,0)
  check(Number.isFinite(depth+shifts[1]),"Invalid stack reference plane")
  return {source,device,ports,S,loss,reference_planes_nm:[-shifts[0],depth+shifts[1]],
    incoming,outgoing,incident_W,outgoing_W,deficit_W:incident_W-outgoing_W,
    reciprocity_error,unitarity_error,passive_at_1e_8:positive(loss,1e-8),
    evaluations:evaluations+reverse.evaluations,
    warnings:['propagating_channels_only','harmonic_refinement_required']}
}
