'use strict'
const solve=require('./oblique.cjs')
const transfer=require('./conicalvolume.cjs')
const tau=2*Math.PI
const positive=x=>Number.isFinite(x)&&x>0
const check=(ok,msg)=>{if(!ok)throw Error(msg)}
// Fourier coefficients of E* Im(epsilon) E. Include each conjugate
// pair once. Average each harmonic exactly over a finite x pixel.
function pair(a,b) {
  let x=0,y=0
  for(let k=0;k<a.loss_channels.length;k++) {
    const [u,v]=a.loss_channels[k],[s,t]=b.loss_channels[k]
    x+=u*s+v*t
    y+=u*t-v*s
  }
  return [x,y]
}
// Split homogeneous material at receiver faces before solving. Optical
// ports at these fictitious interfaces cancel. Keep parent layer totals.
function aligned(request) {
  const {stack,volume,integral}=request
  const nz=volume.shape[1]
  check(integral&&Number.isInteger(nz)&&nz>0&&nz<=256,'Use integral and a valid depth grid')
  const depth=stack.layers.reduce((s,l)=>s+l.thickness_nm,0)
  check(positive(depth),'Invalid depth')
  const pieces=[],parents=[],cuts=[]
  let top=0,z=1
  stack.layers.forEach((layer,i)=>{
    const end=top+layer.thickness_nm
    function append(x) {
      check(x-top>64*Number.EPSILON*depth,'Unresolved near-coincident depth boundaries')
      pieces.push({...layer,thickness_nm:x-top})
      parents.push(i)
      cuts.push({layer:i,start_nm:top,end_nm:x})
      top=x
    }
    while(z<nz&&depth*z/nz<end) {
      append(depth*z/nz)
      z++
    }
    append(end)
    if(z<nz&&depth*z/nz===end)z++
  })
  const result=crystalheat({...request,align_depth:false,stack:{...stack,layers:pieces}})
  const rows=stack.layers.map(()=>({})),power=rows.map(()=>0)
  result.layers.forEach((row,j)=>{
    const parent=rows[parents[j]]
    for(const key in row)parent[key]=(parent[key]??0)+row[key]
    power[parents[j]]+=result.volume.layer_W[j]
    cuts[j].power_W=result.volume.layer_W[j]
  })
  return {...result,layers:rows,depth_segments:cuts,volume:{...result.volume,layer_W:power}}
}

// amplitudes[order][mode] multiplies the supplied Jones field.
// Unit row norms preserve measured marginal irradiances. Independent
// mode powers add, so the pair matrix is positive semidefinite.
function correlations(coherence,n) {
  if(coherence===undefined)return null
  const {source,amplitudes:A}=coherence??{}
  const rank=A?.[0]?.length
  check(typeof source==='string'&&source.trim()&&Array.isArray(A)&&A.length===n&&
    rank>=1&&rank<=64&&A.every(row=>Array.isArray(row)&&row.length===rank&&
      row.every(z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite))&&
      Math.abs(row.reduce((s,[x,y])=>s+x*x+y*y,0)-1)<1e-12),
    'Use one labeled unit vector of modal amplitudes per order')
  const normalized=A.map(row=>{
    const norm=Math.hypot(...row.flat())
    return row.map(([x,y])=>[x/norm,y/norm])
  })
  return {source,degree:normalized.map((row,i)=>normalized.map((other,j)=>{
    if(i===j)return [1,0]
    let re=0,im=0
    row.forEach(([a,b],k)=>{
      const [x,y]=other[k]
      re+=a*x+b*y
      im+=a*y-b*x
    })
    return [re,im]
  }))}
}

function crystalheat(request) {
  const {surface_kernel=false,align_depth=false,stack,source,wavelength_nm:w,period_nm:P,orders,volume,integral=false,intervals=16,mirror_gap_nm:gap}=request
  const {incident_n:n=1,substrate_n,layers}=stack
  check(typeof source==='string'&&source.trim()&&positive(w)&&positive(P)&&positive(n)&&
    Array.isArray(orders)&&orders.length>0&&orders.length<=32&&
    new Set(orders.map(o=>o.m)).size===orders.length&&Array.isArray(layers)&&layers.length&&
    layers.every(l=>positive(l.thickness_nm))&&Number.isInteger(intervals)&&
    intervals>=4&&intervals<=256&&intervals%4===0,'Invalid crystal or source sampling')
  check(typeof integral==='boolean'&&(!integral||orders.length**2*layers.length<=256),
        'Reduce integrated order pairs or layer count')
  check(typeof align_depth==='boolean','Use boolean align_depth')
  check(typeof surface_kernel==='boolean'&&(!surface_kernel||integral),'Surface kernel needs integrated depth')
  if(align_depth)return aligned(request)
  const coherence=correlations(request.coherence,orders.length)
  const irradiance=orders.reduce((s,o)=>s+o.normal_W_m2,0)
  const receiver=transfer(volume,{P,profiles:layers,incident:irradiance,source,nz:intervals})
  const X=volume.shape[0]
  check(layers.length*(intervals+1)*X*orders.length**2<=4e6,'Reduce crystal heating budget')
  const beams=orders.map(({m,jones,normal_W_m2:I})=>{
    const s=m*w/(n*P)
    check(Number.isSafeInteger(m)&&Math.abs(m)<=10000&&positive(I)&&Math.abs(s)<1,
      'Expected propagating integer orders and normal irradiance')
    const angle_deg=Math.asin(s)*360/tau
    const model={incident_n:n,substrate_n,layers,angle_deg,wavelength_nm:w,
      excitation:{source,jones,intervals,integral,fields:!integral}}
    if(integral&&orders.length>1)return {m,angle_deg,I,model}
    const profile=gap===undefined?solve(model).profile:solve.terminated(model,gap)
    return {m,angle_deg,I,profile}
  })
  const joint=integral&&orders.length>1
  const depth=layers.reduce((s,l)=>s+l.thickness_nm,0)
  const modes=beams.map(b=>b.m)
  const maxK=surface_kernel?tau*(Math.max(...modes)-Math.min(...modes))/P:0
  const harmonics=[]
  if(joint)solve.joint(beams.map(b=>b.model),gap,maxK).forEach((r,i)=>Object.assign(beams[i],r))
  const pairs=[]
  for(let i=0;i<beams.length;i++) for(let j=i;j<beams.length;j++) {
    const a=beams[i],b=beams[j],h=Math.PI*(b.m-a.m)/X
    const factor=(i===j?1:2*Math.sin(h)/h)*Math.sqrt(a.I)*Math.sqrt(b.I)
    const [u,v]=coherence?coherence.degree[i][j]:[1,0]
    const phases=Array.from({length:X},(_,k)=>{
      const phi=h*(2*k+1-X)
      const c=factor*Math.cos(phi),s=factor*Math.sin(phi)
      return [c*u-s*v,-s*u-c*v]
    })
    const term={m:b.m-a.m,coefficient_W_m:[0,0]}
    if(surface_kernel&&i!==j)harmonics.push(term)
    pairs.push({i,j,phases,u,v,term})
  }
  let top=0
  const report=layers.map(({thickness_nm:d},l)=>{
    const tile=receiver.layer(top,d)
    const data=beams.map(b=>b.profile.layers[l])
    const mean=key=>data.reduce((s,row,i)=>s+beams[i].I*row[key],0)/irradiance
    if(integral) {
      // All mixed terms integrate to zero over one full period.
      const average=key=>data[0][key].map((_,k)=>data.reduce((s,row,i)=>
        s+beams[i].I*row[key][k],0)/irradiance)
      const panels=average('panel_A'),moments=average('panel_centered_nm')
      const stripes=panels.map(p=>Array(X).fill(p))
      for(const {i,j,phases,u,v,term} of pairs)if(i!==j) {
        if(surface_kernel) {
          const k=tau*Math.abs(term.m)/P
          const [x,y]=solve.weighted(beams[i].records[l],beams[j].records[l],k,top,depth,d)
          const s=2e-9*Math.sqrt(beams[i].I)*Math.sqrt(beams[j].I)/(1+Math.exp(-2*k*depth))
          term.coefficient_W_m[0]+=s*(x*u-y*v)
          term.coefficient_W_m[1]+=s*(x*v+y*u)
        }
        const cross=solve.cross(beams[i].records[l],beams[j].records[l])
        cross.forEach(([a,b],z)=>{
          for(let k=0;k<X;k++)
            stripes[z][k]+=(a*phases[k][0]+b*phases[k][1])/irradiance
        })
      }
      check(stripes.every(row=>row.every(v=>v>=0)),'Unresolved integrated interference')
      tile.distribute(panels,moments,stripes)
      top+=d
      const volume_A=mean('volume_A'),flux_A=mean('A')
      return {volume_A,flux_A,volume_error:volume_A-flux_A,clipped:0,
              depth_change:mean('depth_change'),simpson_error:mean('simpson_error')}
    }
    let clipped=0
    for(let z=0;z<=intervals;z++) {
      const density=Array(X).fill(0)
      for(const {i,j,phases} of pairs) {
        const [a,b]=pair(data[i].planes[z],data[j].planes[z])
        for(let k=0;k<X;k++) density[k]+=a*phases[k][0]+b*phases[k][1]
      }
      for(let k=0;k<X;k++) {
        const q=density[k]*tau/w
        if(q<0) clipped-=q*d*(z===0||z===intervals?1:z%2?4:2)/(3*intervals*X*irradiance)
        tile.add(z,k/X-.5,1/X,Math.max(0,q)*1e9)
      }
    }
    check(clipped<=1e-11,'Negative heat density')
    tile.finish()
    top+=d
    const volume_A=mean('integrated')+clipped,flux_A=mean('A')
    return {volume_A,flux_A,volume_error:volume_A-flux_A,clipped,depth_change:mean('depth_change')}
  })
  const rays=beams.map(({m,angle_deg,profile:{R,T,A,balance_error}})=>({m,angle_deg,R,T,A,balance_error}))
  return {...(gap===undefined?{}:{mirror_gap_nm:gap}),...(coherence?{coherence}:{}),...(surface_kernel?{harmonics}:{}),rays,layers:report,volume:receiver.finish(report)}
}

module.exports=crystalheat
