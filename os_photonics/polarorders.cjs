'use strict'
const conical=require('./conical.cjs')
const check=(ok,msg)=>{if(!ok)throw new RangeError(msg)}
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)
// Use fixed Cartesian rows to remove all order-basis sign discontinuities.
function cartesian({m,side,direction,p_axis:p,s_axis:s,jones:J}) {
  const field=p.map((v,i)=>J[0].map((z,j)=>z.map((x,k)=>v*x+s[i]*J[1][j][k])))
  return {m,side,direction,field}
}
function difference(a,b,t=0,c=b) {
  check(a.length===b.length&&a.length===c.length,'Missing propagating order')
  let e=0
  for(let i=0;i<a.length;i++) {
    const x=a[i],y=b[i],z=c[i]
    check([y,z].every(v=>v.m===x.m&&v.side===x.side),'Changed diffraction order')
    // Interpolate in the laboratory frame, then restore transversality.
    for(let j=0;j<2;j++) for(let k=0;k<2;k++) {
      const v=y.field.map((r,h)=>(1-t)*r[j][k]+t*z.field[h][j][k])
      const longitudinal=dot(v,x.direction)
      e+=v.reduce((sum,w,h)=>sum+(w-longitudinal*x.direction[h]-x.field[h][j][k])**2,0)
    }
  }
  return Math.sqrt(e)
}

module.exports=function polarized({device,wavelengths_nm:ws,harmonics,source,amplitude_atol,slices}) {
  const {period_nm:P,angle_deg:a=0,azimuth_deg:phi=0,incident_n:n=1,substrate_n:ns=1}=device
  check(typeof source==='string'&&source.trim()&&slices===undefined&&
    ['wavelength_nm','harmonics','slices'].every(k=>device[k]===undefined)&&
    Number.isFinite(amplitude_atol)&&amplitude_atol>0,'Provide source, device and positive tolerance')
  check(Array.isArray(harmonics)&&harmonics.length===2&&harmonics.every(Number.isInteger)&&
    harmonics[0]>0&&harmonics[0]<harmonics[1]&&harmonics[1]<=12,'Use two increasing harmonic levels')
  const [low,high]=harmonics
  check(Array.isArray(ws)&&ws.length>=2&&ws.length<=64&&
    ws.every((w,i)=>Number.isFinite(w)&&w>0&&(!i||ws[i-1]<w))&&
    (4*ws.length-3)*(device.layers?.length??1)*(2*high+1)**3<=120000,'Check wavelengths or reduce budget')
  const alpha=(phi%360)*Math.PI/180,slope=n*Math.sin(a*Math.PI/180)
  const x=slope*Math.cos(alpha),y=slope*Math.sin(alpha),edges=[]
  for(const port of [n,ns]) if(port>=Math.abs(y)) {
    const q=Math.sqrt((port-y)*(port+y))
    for(let m=-high;m<=high;m++) if(m)
      for(const sign of [-1,1]) edges.push(P*(sign*q-x)/m)
  }
  function at(wavelength_nm) {
    const run=h=>{
      const r=conical({...device,wavelength_nm,harmonics:h})
      check(r.balance_norm<=1e-8,'Unresolved power balance')
      return r
    }
    const out=run(high),orders=out.orders.map(cartesian)
    const fourier=difference(orders,run(low).orders.map(cartesian))
    return {wavelength_nm,orders,fourier,layer_loss:out.layer_loss,incident:out.incident}
  }
  const nodes=ws.map(at)
  const intervals=ws.slice(1).map((b,i)=>{
    const a=ws[i],cutoffs_nm=[...new Set(edges.filter(w=>w>=a&&w<=b))]
    if(cutoffs_nm.length)return {status:'cutoff',cutoffs_nm}
    const checks=[.25,.5,.75].map(t=>{
      const {wavelength_nm,orders,fourier}=at(a+(b-a)*t)
      const interpolation=difference(orders,nodes[i].orders,t,nodes[i+1].orders)
      return {wavelength_nm,fourier,interpolation}
    })
    const peak=Math.max(nodes[i].fourier,nodes[i+1].fourier,...checks.flatMap(c=>[c.fourier,c.interpolation]))
    return {status:peak<=amplitude_atol?'sampled':'unresolved',peak,checks}
  })
  return {schema:'os-photonics/vector-orders/1',source,device,harmonics,amplitude_atol,
    basis:'exp(-iwt), +z incidence, unit power p,s to Cartesian xyz, R front T back',nodes,intervals}
}
