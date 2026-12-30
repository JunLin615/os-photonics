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
  for(let k=0;k<3;k++) {
    const [u,v]=a.loss_channels[k],[s,t]=b.loss_channels[k]
    x+=u*s+v*t
    y+=u*t-v*s
  }
  return [x,y]
}
module.exports=function crystalheat({stack,source,wavelength_nm:w,period_nm:P,orders,volume,integral=false,intervals=16,mirror_gap_nm:gap}) {
  const {incident_n:n=1,substrate_n,layers}=stack
  check(typeof source==='string'&&source.trim()&&positive(w)&&positive(P)&&positive(n)&&
    Array.isArray(orders)&&orders.length>0&&orders.length<=32&&
    new Set(orders.map(o=>o.m)).size===orders.length&&Array.isArray(layers)&&layers.length&&
    layers.every(l=>positive(l.thickness_nm))&&Number.isInteger(intervals)&&
    intervals>=4&&intervals<=256&&intervals%4===0,'Invalid crystal or source sampling')
  check(typeof integral==='boolean'&&(!integral||orders.length===1),
        'Integrated depth requires one plane wave')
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
    const profile=gap===undefined?solve(model).profile:solve.terminated(model,gap)
    return {m,angle_deg,I,profile}
  })
  const pairs=[]
  for(let i=0;i<beams.length;i++) for(let j=i;j<beams.length;j++) {
    const a=beams[i],b=beams[j],h=Math.PI*(b.m-a.m)/X
    const factor=(i===j?1:2*Math.sin(h)/h)*Math.sqrt(a.I)*Math.sqrt(b.I)
    const phases=Array.from({length:X},(_,k)=>{
      const phi=h*(2*k+1-X)
      return [factor*Math.cos(phi),-factor*Math.sin(phi)]
    })
    pairs.push({i,j,phases})
  }
  let top=0
  const report=layers.map(({thickness_nm:d},l)=>{
    const tile=receiver.layer(top,d)
    const data=beams.map(b=>b.profile.layers[l])
    const mean=key=>data.reduce((s,row,i)=>s+beams[i].I*row[key],0)/irradiance
    if(integral) {
      const {panel_A,panel_centered_nm,volume_A,A,simpson_error,depth_change}=data[0]
      tile.uniform(panel_A,panel_centered_nm)
      top+=d
      return {volume_A,flux_A:A,volume_error:volume_A-A,clipped:0,depth_change,simpson_error}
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
  return {...(gap===undefined?{}:{mirror_gap_nm:gap}),rays,layers:report,volume:receiver.finish(report)}
}
